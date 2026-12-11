"""Export a redacted agent trajectory (tool calls, tool outputs, assistant text) from a Claude Code
session JSONL. The task prompt and all system/context messages are omitted; personal paths, user names
and e-mail addresses are redacted; long tool outputs are truncated."""
import sys, json, re, os, getpass
src, dst = sys.argv[1], sys.argv[2]
# Private values come from the environment so that this file names none of them:
# TRACE_USER (default: the login name), TRACE_SESSION_IDS and TRACE_DROP_TERMS ('|'-separated regex
# alternatives; events matching them are dropped). TRACE_DROP_TERMS is required.
if 'TRACE_DROP_TERMS' not in os.environ: sys.exit('set TRACE_DROP_TERMS (private terms to drop)')
NEVER = re.compile(r'(?!)')
SESS = os.environ.get('TRACE_SESSION_IDS', '')
RED = [(re.compile(r'[A-Za-z]:[\\/]+Users[\\/]+[^\\/\s"\']+', re.I), '<HOME>'),
       (re.compile(r'/(mnt/)?c~/\s"\']+', re.I), '<HOME>'),
       (re.compile(r'[\w.+-]+@[\w-]+\.[\w.]+'), '<email>'),
       (re.compile(re.escape(os.environ.get('TRACE_USER') or getpass.getuser()), re.I), '<user>'),
       (re.compile(SESS) if SESS else NEVER, '<session>')]
DROP = re.compile(os.environ['TRACE_DROP_TERMS'], re.I) if os.environ['TRACE_DROP_TERMS'] else NEVER
def red(s):
    for r, t in RED: s = r.sub(t, s)
    return s
out = []; first_user = True
for line in open(src, encoding='utf-8'):
    d = json.loads(line)
    if d.get('type') not in ('user', 'assistant'): continue
    m = d.get('message', {}); content = m.get('content')
    if isinstance(content, str): content = [{'type': 'text', 'text': content}]
    for b in content or []:
        if d['type'] == 'assistant':
            if b.get('type') == 'text': out.append({'role': 'assistant', 'text': red(b['text'])})
            elif b.get('type') == 'tool_use': out.append({'role': 'tool_call', 'tool': b['name'], 'input': json.loads(red(json.dumps(b['input'])))})
        else:
            if b.get('type') == 'tool_result':
                c = b.get('content')
                if isinstance(c, list): c = '\n'.join(x.get('text', '') for x in c if isinstance(x, dict))
                c = red(str(c))
                if len(c) > 4000: c = c[:2000] + '\n...[truncated]...\n' + c[-1500:]
                out.append({'role': 'tool_result', 'text': c})
            elif b.get('type') == 'text' and first_user:
                out.append({'role': 'user', 'text': '[task prompt omitted: instructions to pick one open OpenRSI-Physics / Physics Commons problem, solve, red-team and replay it, and prepare a local submission package without posting anything]'})
                first_user = False
out = [o for o in out if not DROP.search(json.dumps(o, ensure_ascii=False))]
with open(dst, 'w', encoding='utf-8') as f:
    for o in out: f.write(json.dumps(o, ensure_ascii=False) + '\n')
print(len(out), 'events')
