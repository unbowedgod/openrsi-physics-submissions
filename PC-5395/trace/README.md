# AI trajectory

Redacted record of the Claude Code (Claude Opus 5.5) sessions that produced this package, one JSON object per line.

Fields: `session` (which agent run), `t` (UTC timestamp), `role` (user or assistant), `kind` (`text`, `tool_use` or `tool_result`), then `content` for text and tool output, or `name` and `input` for a tool call; `id`, `tool_use_id` and `is_error` link calls to their results.

Sessions included:
- `solver`: the main run (double-Markov lemma, integer Farkas certificates, the CDM inequality).
- `redteam-subagent`: an independent Claude red-team pass.
- `referee-unfinished`: a second referee run that stopped before giving a verdict; its interim scans are included as they ran.

What was removed: the harness system prompt, tool and skill lists, memory and personal instruction files, MCP server instructions, hidden reasoning blocks and `<system-reminder>` blocks. Every line was then scrubbed of home-folder and temp paths (shown as `~`, `<tmp>` or `<scratch>`), user and host names, e-mail addresses, access tokens and the names of unrelated private projects (shown as `<private>`). Nothing else was edited: the commands, outputs and the agent's own wording are as they ran, including dead ends.
