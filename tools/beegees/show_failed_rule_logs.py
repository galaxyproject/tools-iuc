"""Print the log files of failed BeeGees (Snakemake) rules to stderr.

Called by the Galaxy wrapper when `beegees run` fails. Snakemake only says
"check log file(s) for error details", and those files live in the job's
working directory, which users cannot open. This prints the end of each
failed rule's log so the actual error shows up in the job's stderr.

Never fails: any problem here is reported and exit status stays 0, so the
wrapper's own exit code decides the job state.

Usage:
    python show_failed_rule_logs.py [--snakemake-log-dir .snakemake/log] [--lines 50]
"""

import argparse
import glob
import os
import re
import sys

# "Error in rule multiqc_plots:" starts a block; within it,
# "    log: /a.log, /b.log (check log file(s) for error details)"
RULE_RE = re.compile(r'^Error in rule (\S+):\s*$')
LOG_RE = re.compile(r'^\s+log:\s+(.+?)\s+\(check log file\(s\) for error details\)\s*$')
MAX_RULES = 5

# Values that must never reach Galaxy's job stderr (stored and shared with the history)
SECRET_ENV_VARS = ('NCBI_API_KEY',)


def say(msg=''):
    print(msg, file=sys.stderr)


def latest_snakemake_log(log_dir):
    logs = glob.glob(os.path.join(log_dir, '*.snakemake.log'))
    return max(logs, key=os.path.getmtime) if logs else None


def failed_rule_logs(snakemake_log):
    """Return [(rule, [log paths])] for each failed rule, in order, without duplicates."""
    found = []
    seen = set()
    rule = None
    with open(snakemake_log, errors='replace') as fh:
        for line in fh:
            m = RULE_RE.match(line)
            if m:
                rule = m.group(1)
                continue
            m = LOG_RE.match(line)
            if m and rule:
                paths = [p.strip() for p in m.group(1).split(',') if p.strip()]
                key = (rule, tuple(paths))
                if key not in seen:
                    seen.add(key)
                    found.append((rule, paths))
                rule = None
    return found


def redact(text, secrets):
    for s in secrets:
        text = text.replace(s, '***')
    return text


def tail(path, n):
    with open(path, errors='replace') as fh:
        return fh.readlines()[-n:]


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument('--snakemake-log-dir', default=os.path.join('.snakemake', 'log'))
    p.add_argument('--lines', type=int, default=50)
    args = p.parse_args()

    secrets = [v for v in (os.environ.get(k, '').strip() for k in SECRET_ENV_VARS) if v]

    snakemake_log = latest_snakemake_log(args.snakemake_log_dir)
    if not snakemake_log:
        say(f'[BeeGees] No Snakemake log found in {args.snakemake_log_dir}; see the Snakemake output above.')
        return
    failures = failed_rule_logs(snakemake_log)
    if not failures:
        say('[BeeGees] Snakemake reported no failed rule with a log file; see the Snakemake output above.')
        return

    for rule, paths in failures[:MAX_RULES]:
        for path in paths:
            say()
            if not os.path.isfile(path):
                say(f'[BeeGees] Rule {rule} failed; its log {path} was not written.')
                continue
            say(f'[BeeGees] Rule {rule} failed; last {args.lines} lines of {path}:')
            say('-' * 72)
            for line in tail(path, args.lines):
                say(redact(line.rstrip('\n'), secrets))
            say('-' * 72)
    if len(failures) > MAX_RULES:
        say(f'[BeeGees] ... and {len(failures) - MAX_RULES} more failed rule(s).')


if __name__ == '__main__':
    try:
        main()
    except Exception as e:  # reporting must never mask the real failure
        say(f'[BeeGees] Could not show failed rule logs: {e}')
