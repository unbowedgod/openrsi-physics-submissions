# AI trajectory (audit run)

Redacted record of the Claude Code (Claude Opus 5.5) audit run behind these challenges, gzipped, one JSON object per line.

Fields: `session` (`lead`, or an auditor subagent `auditor-b00` to `auditor-b22`), `t` (UTC timestamp), `role` (user or assistant), `kind` (`text`, `tool_use` or `tool_result`), then `content` for text and tool output, or `name` and `input` for a tool call; `id`, `tool_use_id` and `is_error` link calls to their results.

The auditor subagents each read the sources of a batch of problems and wrote raw flags. Those flags were never verified and are **not claims**. Only the 17 challenges listed in `../README.md` are claims; for each of them the lead agent re-opened every source, and every quote was checked again on 11 December 2026 before filing.

What was removed: the harness system prompt, tool and skill lists, memory and personal instruction files, MCP server instructions, hidden reasoning blocks and `<system-reminder>` blocks. Every line was then scrubbed of home-folder and temp paths (shown as `~`, `<tmp>` or `<scratch>`), user and host names, e-mail addresses, access tokens and the names of unrelated private projects (shown as `<private>`). Nothing else was edited.
