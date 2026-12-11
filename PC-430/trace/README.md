# AI trajectory (redacted)

Session exports of the autonomous AI run that produced this package, one gzipped JSON-lines file per
session (solver / referee / fix-up, or Codex research / review / revision / packaging rounds).
Each line is one event: `role` (user, assistant, tool), `kind` (text, tool_call, tool_output),
`name` (tool), `content` or `input`.

Redaction: only user and assistant text, tool calls and tool outputs are kept. System prompts, tool and
skill listings, CLAUDE.md / AGENTS.md, memory and MCP-server instructions and model reasoning are
dropped. Personal paths, user and machine names, e-mail addresses, tokens and names of unrelated
projects are replaced by placeholders (`~`, `[user]`, `machine-1`, `machine-2`, `[email]`, `[token]`,
`[private-project]`). Tool outputs longer than 40,000 characters are truncated.
Earlier rounds that are not included here are summarized in log.md.
