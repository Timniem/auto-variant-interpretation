"""Provider adapters behind one small interface.

Agents talk to `LLMClient.complete()` with provider-neutral messages:

    {"role": "user", "content": "..."}
    {"role": "assistant", "content": "...", "tool_calls": [ToolCall, ...], "raw": ...}
    {"role": "tool", "tool_call_id": "...", "name": "...", "content": "...", "is_error": False}

One adapter, OpenAIClient (Chat Completions), covers both supported providers:
the OpenAI API and a local OpenAI-compatible server (Ollama, LM Studio, vLLM,
llama.cpp) reached through `base_url`.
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
    if provider not in {"openai", "local"}:
        return f"unknown provider '{provider}' (use the OpenAI API or a local LLM)"
    if not profile.get("model"):
        return "no model set"
    if provider == "openai" and not profile.get("api_key"):
        return f"missing API key ({profile.get('api_key_secret')})"
    if provider == "local" and not profile.get("base_url"):
        return "no base URL set for the local server"
    return None


def make_client(profile_name: str) -> LLMClient:
    profile = settings.llm_profile(profile_name)
    problem = profile_problem(profile)
    if problem:
        raise LLMError(f"LLM profile '{profile_name}': {problem}")
    return OpenAIClient(profile)


async def check_connection(profile: Dict[str, Any]) -> Dict[str, Any]:
    """Ask the server which models it serves and send the model a one-word prompt.
    Returns {"ok", "error", "models", "reply"}; never raises."""
    problem = profile_problem(profile)
    if problem:
        return {"ok": False, "error": problem, "models": [], "reply": ""}
    client = OpenAIClient(profile)
    models: List[str] = []
    try:
        page = await client.client.models.list()
        models = sorted(m.id for m in page.data)
    except Exception:  # not every local server lists models; the prompt below decides
        pass
    try:
        reply = await client.complete("Answer with one word.", [{"role": "user", "content": "Say OK."}], [])
    except Exception as exc:
        hint = ""
        if models and profile.get("model") not in models:
            hint = f" The server has: {', '.join(models[:20])}."
        return {"ok": False, "error": f"{type(exc).__name__}: {exc}"[:500] + hint, "models": models, "reply": ""}
    return {"ok": True, "error": None, "models": models, "reply": reply.text.strip()[:200]}


# ---------------------------------------------------------------------------
# OpenAI API and local OpenAI-compatible servers (Ollama, LM Studio, vLLM, llama.cpp)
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
        # The OpenAI profile always talks to api.openai.com; a local server needs its base URL and rarely a key.
        base_url = profile.get("base_url") if profile.get("provider") == "local" else None
        self.client = openai.AsyncOpenAI(api_key=profile.get("api_key") or "not-needed", base_url=base_url or None,
                                         timeout=float(profile.get("timeout", 300)), max_retries=1,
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
            # OpenAI's newer models reject max_tokens; local servers mostly know only max_tokens.
            key = "max_completion_tokens" if self.profile.get("provider") == "openai" else "max_tokens"
            kwargs[key] = int(self.profile["max_tokens"])
        if self.profile.get("effort") and self.profile.get("provider") == "openai":
            kwargs["reasoning_effort"] = self.profile["effort"]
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
