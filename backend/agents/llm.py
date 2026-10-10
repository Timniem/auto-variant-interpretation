"""Provider adapters behind one small interface.

Agents talk to `LLMClient.complete()` with provider-neutral messages:

    {"role": "user", "content": "..."}
    {"role": "assistant", "content": "...", "tool_calls": [ToolCall, ...], "raw": ...}
    {"role": "tool", "tool_call_id": "...", "name": "...", "content": "...", "is_error": False}

Two adapters cover the field: AnthropicClient (Messages API) and OpenAIClient
(Chat Completions), which also reaches local servers such as Ollama, vLLM,
llama.cpp and LM Studio through `base_url`.
"""

import json
import re
import time
import uuid
from dataclasses import dataclass, field
from typing import Any, Dict, List, Optional

import settings
import request_log


class LLMError(Exception):
    pass


@dataclass
class ToolCall:
    id: str
    name: str
    arguments: Dict[str, Any]
    parse_error: Optional[str] = None


@dataclass
class LLMReply:
    text: str
    tool_calls: List[ToolCall] = field(default_factory=list)
    raw: Any = None  # provider-native assistant content, replayed as-is on the next turn
    usage: Dict[str, int] = field(default_factory=dict)


class LLMClient:
    profile: Dict[str, Any]

    async def complete(self, system: str, messages: List[Dict[str, Any]], tools: List[Dict[str, Any]],
                       want_json: bool = False) -> LLMReply:
        raise NotImplementedError


def profile_problem(profile: Dict[str, Any]) -> Optional[str]:
    """Why this profile cannot be used right now, or None."""
    provider = profile.get("provider")
    if provider not in {"anthropic", "openai"}:
        return f"unknown provider '{provider}'"
    if not profile.get("model"):
        return "no model set"
    if not profile.get("api_key") and (provider == "anthropic" or not profile.get("base_url")):
        return f"missing API key ({profile.get('api_key_secret')})"
    return None


def make_client(profile_name: str) -> LLMClient:
    profile = settings.llm_profile(profile_name)
    problem = profile_problem(profile)
    if problem:
        raise LLMError(f"LLM profile '{profile_name}': {problem}")
    if profile["provider"] == "anthropic":
        return AnthropicClient(profile)
    return OpenAIClient(profile)


# ---------------------------------------------------------------------------
# Anthropic
# ---------------------------------------------------------------------------


class AnthropicClient(LLMClient):
    def __init__(self, profile: Dict[str, Any]):
        import anthropic

        self.profile = profile
        self.client = anthropic.AsyncAnthropic(api_key=profile["api_key"], base_url=profile.get("base_url") or None,
                                             http_client=request_log.sdk_http_client(anthropic))

    def _messages(self, messages: List[Dict[str, Any]]) -> List[Dict[str, Any]]:
        out: List[Dict[str, Any]] = []
        for m in messages:
            if m["role"] == "assistant":
                if m.get("raw") is not None:
                    content = m["raw"]
                else:
                    content = ([{"type": "text", "text": m["content"]}] if m.get("content") else []) + [
                        {"type": "tool_use", "id": c.id, "name": c.name, "input": c.arguments} for c in m.get("tool_calls", [])
                    ]
                out.append({"role": "assistant", "content": content})
                continue
            if m["role"] == "tool":
                block = {"type": "tool_result", "tool_use_id": m["tool_call_id"], "content": m["content"]}
                if m.get("is_error"):
                    block["is_error"] = True
            else:
                block = {"type": "text", "text": m["content"]}
            # Tool results and any follow-up text go back together in one user turn.
            if out and out[-1]["role"] == "user" and isinstance(out[-1]["content"], list):
                out[-1]["content"].append(block)
            else:
                out.append({"role": "user", "content": [block]})
        return out

    async def complete(self, system, messages, tools, want_json=False) -> LLMReply:
        extra_body: Dict[str, Any] = {}
        extra_headers: Dict[str, str] = {}
        if self.profile.get("effort"):
            extra_body["output_config"] = {"effort": self.profile["effort"]}
        if self.profile.get("fallbacks", True) and not self.profile.get("base_url"):
            # Server-side fallback: if a safety classifier declines, the API retries on another model.
            extra_headers["anthropic-beta"] = "server-side-fallback-2026-07-01"
            extra_body["fallbacks"] = "default"
        kwargs: Dict[str, Any] = {}
        if tools:
            kwargs["tools"] = [{"name": t["name"], "description": t["description"], "input_schema": t["parameters"]} for t in tools]
        start = time.monotonic()
        try:
            response = await self.client.messages.create(
                model=self.profile["model"],
                max_tokens=int(self.profile.get("max_tokens", 16000)),
                system=system,
                messages=self._messages(messages),
                extra_body=extra_body or None,
                extra_headers=extra_headers or None,
                **kwargs,
            )
        except Exception as exc:
            request_log.log_sdk_failure(exc, f"{self.client.base_url}v1/messages", start)
            raise
        if response.stop_reason == "refusal":
            raise LLMError("the model declined this request")
        text = "".join(b.text for b in response.content if b.type == "text")
        calls = [ToolCall(id=b.id, name=b.name, arguments=dict(b.input or {})) for b in response.content if b.type == "tool_use"]
        raw = [b.model_dump(exclude_none=True) for b in response.content]
        usage = {"input_tokens": response.usage.input_tokens, "output_tokens": response.usage.output_tokens}
        return LLMReply(text=text, tool_calls=calls, raw=raw, usage=usage)


# ---------------------------------------------------------------------------
# OpenAI-compatible (OpenAI, Ollama, vLLM, llama.cpp, LM Studio, ...)
# ---------------------------------------------------------------------------

_JSON_BLOCK = re.compile(r"\{.*\}", re.DOTALL)


def text_tool_calls(text: str, tool_names: List[str]) -> List[ToolCall]:
    """Small local models sometimes write a tool call as JSON text instead of
    using the tool-call channel. Recover the common shapes:
    {"name": "x", "arguments": {...}} / {"tool": "x", "parameters": {...}}."""
    match = _JSON_BLOCK.search(text or "")
    if not match:
        return []
    try:
        obj = json.loads(match.group(0))
    except json.JSONDecodeError:
        return []
    items = obj if isinstance(obj, list) else [obj]
    calls = []
    for item in items:
        if not isinstance(item, dict):
            continue
        name = item.get("name") or item.get("tool") or item.get("function")
        args = item.get("arguments") or item.get("parameters") or item.get("args") or {}
        if name in tool_names and isinstance(args, dict):
            calls.append(ToolCall(id=f"call_{uuid.uuid4().hex[:8]}", name=name, arguments=args))
    return calls


class OpenAIClient(LLMClient):
    def __init__(self, profile: Dict[str, Any]):
        import openai

        self.profile = profile
        self.client = openai.AsyncOpenAI(api_key=profile.get("api_key") or "not-needed", base_url=profile.get("base_url") or None,
                                         http_client=request_log.sdk_http_client(openai))

    def _messages(self, system: str, messages: List[Dict[str, Any]]) -> List[Dict[str, Any]]:
        out: List[Dict[str, Any]] = [{"role": "system", "content": system}]
        for m in messages:
            if m["role"] == "assistant":
                msg: Dict[str, Any] = {"role": "assistant", "content": m.get("content") or ""}
                if m.get("tool_calls"):
                    msg["tool_calls"] = [
                        {"id": c.id, "type": "function", "function": {"name": c.name, "arguments": json.dumps(c.arguments)}}
                        for c in m["tool_calls"]
                    ]
                out.append(msg)
            elif m["role"] == "tool":
                out.append({"role": "tool", "tool_call_id": m["tool_call_id"], "content": m["content"]})
            else:
                out.append({"role": "user", "content": m["content"]})
        return out

    async def complete(self, system, messages, tools, want_json=False) -> LLMReply:
        kwargs: Dict[str, Any] = {}
        if tools:
            kwargs["tools"] = [{"type": "function", "function": {"name": t["name"], "description": t["description"], "parameters": t["parameters"]}} for t in tools]
        elif want_json and self.profile.get("json_mode"):
            kwargs["response_format"] = {"type": "json_object"}
        if self.profile.get("max_tokens"):
            kwargs["max_tokens"] = int(self.profile["max_tokens"])
        start = time.monotonic()
        try:
            response = await self.client.chat.completions.create(
                model=self.profile["model"], messages=self._messages(system, messages), **kwargs
            )
        except Exception as exc:
            request_log.log_sdk_failure(exc, f"{self.client.base_url}chat/completions", start)
            raise
        message = response.choices[0].message
        calls = []
        for c in message.tool_calls or []:
            try:
                args = json.loads(c.function.arguments or "{}")
                calls.append(ToolCall(id=c.id, name=c.function.name, arguments=args if isinstance(args, dict) else {}))
            except json.JSONDecodeError as exc:
                calls.append(ToolCall(id=c.id, name=c.function.name, arguments={}, parse_error=str(exc)))
        text = message.content or ""
        if not calls and tools:
            calls = text_tool_calls(text, [t["name"] for t in tools])
            if calls:
                text = ""
        usage = {}
        if response.usage:
            usage = {"input_tokens": response.usage.prompt_tokens, "output_tokens": response.usage.completion_tokens}
        return LLMReply(text=text, tool_calls=calls, usage=usage)
