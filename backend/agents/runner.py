"""Runs one agent: a tool-use loop over its allowed skills, then an optional
structured output that is validated and retried."""

import json
from typing import Any, Awaitable, Callable, Dict, List, Optional

from pydantic import BaseModel, Field, ValidationError

from skills import CaseContext, SkillResult
from skills import registry

from .llm import LLMClient, ToolCall, make_client
from .outputs import OUTPUTS, extract_json, schema_instruction

Emit = Callable[[str, Dict[str, Any]], Awaitable[None]]


class AgentSpec(BaseModel):
    name: str
    title: str = ""
    llm: str = "default"  # LLM profile name, see settings.py
    system: str
    skills: List[str] = Field(default_factory=list)
    output: Optional[str] = None  # a key of outputs.OUTPUTS, or None for free text
    max_steps: int = 6
    output_retries: int = 2
    context: List[str] = Field(default_factory=list)  # skills whose results go in the prompt; empty = all
    only_with_papers: bool = False  # skip the agent when no PubMed paper was found


class CaseState(BaseModel):
    """Everything a chain has built up for one variant."""

    ctx: CaseContext
    results: List[SkillResult] = Field(default_factory=list)
    outputs: Dict[str, Any] = Field(default_factory=dict)
    usage: Dict[str, int] = Field(default_factory=dict)

    def add_usage(self, usage: Dict[str, int]) -> None:
        for key, value in usage.items():
            self.usage[key] = self.usage.get(key, 0) + (value or 0)


def case_prompt(case: CaseState, context: Optional[List[str]] = None) -> str:
    v = case.ctx.variant
    lines = [f"Variant: {v.build} {v.variant_id} (input: {v.input})"]
    if v.lifted_from:
        lines.append(f"Lifted over from {v.lifted_from}")
    if v.ref_matches_genome is False:
        lines.append("WARNING: the given REF does not match the reference genome.")
    if case.ctx.hpo_terms:
        lines.append("Patient phenotype (HPO): " + ", ".join(case.ctx.hpo_terms))
    lines.append("")
    lines.append("Evidence so far:")
    results = [r for r in case.results if not context or r.skill in context]
    if results:
        for r in results:
            lines.append(f"[{r.skill}]")
            lines.append(r.for_model(limit=2500))
    else:
        lines.append("none yet")
    for agent_name, output in case.outputs.items():
        lines.append("")
        lines.append(f"Output of the {agent_name} agent:")
        lines.append(output if isinstance(output, str) else json.dumps(output, indent=1))
    return "\n".join(lines)


async def _run_tool(call: ToolCall, allowed: List[str], case: CaseState) -> SkillResult:
    if call.parse_error:
        return SkillResult(skill=call.name, ok=False, error=f"arguments were not valid JSON: {call.parse_error}")
    if call.name not in allowed:
        return SkillResult(skill=call.name, ok=False, error=f"tool not available; use one of {allowed}")
    return await registry.run(call.name, case.ctx, call.arguments)


async def run_agent(spec: AgentSpec, case: CaseState, emit: Emit,
                    client: Optional[LLMClient] = None) -> Any:
    client = client or make_client(spec.llm)
    tools = registry.tool_specs(spec.skills)
    allowed = [t["name"] for t in tools]
    system = spec.system.strip()
    if spec.output:
        system += "\n\n" + schema_instruction(spec.output)

    messages: List[Dict[str, Any]] = [{"role": "user", "content": case_prompt(case, spec.context)}]
    await emit("agent_started", {"agent": spec.name, "title": spec.title, "model": client.profile.get("model"), "tools": allowed})

    reply = None
    for step in range(spec.max_steps):
        last_step = step == spec.max_steps - 1
        reply = await client.complete(system, messages, tools, want_json=bool(spec.output) and not tools)
        case.add_usage(reply.usage)
        messages.append({"role": "assistant", "content": reply.text, "tool_calls": reply.tool_calls, "raw": reply.raw})
        if reply.text and reply.tool_calls:
            await emit("agent_note", {"agent": spec.name, "text": reply.text})
        if not reply.tool_calls:
            break
        for call in reply.tool_calls:
            await emit("tool_call", {"agent": spec.name, "skill": call.name, "arguments": call.arguments})
            result = await _run_tool(call, allowed, case)
            if result.ok:
                case.results.append(result)
            await emit("tool_result", {"agent": spec.name, **result.model_dump()})
            messages.append({"role": "tool", "tool_call_id": call.id, "name": call.name,
                             "content": result.for_model(), "is_error": not result.ok})
        if step == spec.max_steps - 2:
            messages.append({"role": "user", "content": "Tool budget used up. Answer now without calling tools."})
        if last_step:
            reply = await client.complete(system, messages, tools, want_json=bool(spec.output))
            case.add_usage(reply.usage)
            messages.append({"role": "assistant", "content": reply.text, "tool_calls": reply.tool_calls, "raw": reply.raw})

    text = reply.text if reply else ""
    if not spec.output:
        return text.strip()

    model = OUTPUTS[spec.output]
    for attempt in range(spec.output_retries + 1):
        try:
            return model.model_validate_json(extract_json(text)).model_dump()
        except (ValidationError, ValueError) as exc:
            if attempt == spec.output_retries:
                raise ValueError(f"{spec.name} agent gave no valid {spec.output} output: {exc}") from exc
            await emit("agent_retry", {"agent": spec.name, "error": str(exc)[:500]})
            # Any tool calls in the last reply are left unanswered, so give them a result first.
            for call in reply.tool_calls:
                messages.append({"role": "tool", "tool_call_id": call.id, "name": call.name,
                                 "content": "Not run: answer with the JSON now.", "is_error": True})
            messages.append({"role": "user", "content": f"That reply was not valid: {str(exc)[:800]}\n"
                                                        "Reply with only the corrected JSON object."})
            reply = await client.complete(system, messages, tools, want_json=True)
            case.add_usage(reply.usage)
            messages.append({"role": "assistant", "content": reply.text, "tool_calls": reply.tool_calls, "raw": reply.raw})
            text = reply.text
