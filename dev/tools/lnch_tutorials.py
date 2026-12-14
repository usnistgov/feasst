"""
Submit every tutorial to the queue (slurm), wait for all jobs, and report the result of each.

  python ../dev/tools/lnch_tutorials.py            # from build/, after cmake writes plugins.txt
  python ../dev/tools/lnch_tutorials.py --list     # only print the scripts that would be launched
  python ../dev/tools/lnch_tutorials.py --scratch /scratch # run on the local disk of each node
  python ../dev/tools/lnch_tutorials.py --collect  # only report the results of a previous run
  python ../dev/tools/lnch_tutorials.py --collect --root ~/feasst_ref/v0.25.21

Each tutorial has one of the following results:
  PASS            post_process did not raise an exception. Errors recovered by a restart are shown.
  NO TEST         the simulations finished, but there is no post_process.
  FAIL            post_process raised an exception, or the tutorial could not be submitted.
  COMPLETE        every job finished, but fstio was too old (<= v0.25.21) to write the result.
  DID NOT FINISH  otherwise (e.g., crashed, or out of time or restarts).

The tutorials run with the same parameters that users see.
The only exception is --scratch, which changes where files are written but not the simulations.

Those that are not PASS, NO TEST or COMPLETE are also written to launch_failures.txt.
Exits 1 if there are any of these.
"""

import argparse
import getpass
import json
import re
import subprocess
import sys
import time
from pathlib import Path

EXCLUDE = {'build', 'dev', 'html', 'feasst_test_env', 'library', '.ipynb_checkpoints'}
GOOD = ('PASS', 'NO TEST', 'COMPLETE')
# Checkpoint ends a simulation with an exception so that the queue restarts it.
EXPECTED = re.compile('Terminating because Checkpoint has reached the user input')
ERROR = re.compile('Error|Throw|Segmentation|No such file or directory|DUE TO TIME LIMIT|FAILED')

def read(path):
    """Return the text of a file, or an empty string if there is none."""
    return path.read_text(errors='replace') if path.is_file() else ''

def find_scripts(root, plugins):
    """Return the launch scripts of the main tutorial and of each plugin."""
    scripts = [root / 'tutorial' / 'launch.py']
    for plugin in plugins:
        for script in sorted((root / 'plugin' / plugin).rglob('launch*.py')):
            if not EXCLUDE.intersection(script.relative_to(root).parts):
                scripts.append(script)
    return scripts

def launch(root, script, scratch):
    """Submit a script. Return an error message, or an empty string."""
    extra = []
    if scratch:
        usage = subprocess.run([sys.executable, script.name, '--help'], cwd=script.parent,
                               capture_output=True, text=True, check=False).stdout
        if '--scratch' in usage:
            extra = ['--scratch', scratch]
    print('Running:', script.relative_to(root), *extra, flush=True)
    code = subprocess.run([sys.executable, script.name, '-r', '1'] + extra, cwd=script.parent, check=False).returncode
    return '' if code == 0 else 'exited with ' + str(code) + ' when submitted'

def find_queue_files(root):
    """Return the files with the job ids that were written by fstio."""
    return sorted(path for name in ('tutorial', 'plugin') for path in (root / name).rglob('*_queue_ids.txt'))

def wait(root):
    """
    Wait until none of the jobs are in the queue.
    Read the ids each time, because some tutorials submit others once they complete.
    """
    while True:
        queue = subprocess.run(['squeue', '-h', '-o', '%i', '-u', getpass.getuser()],
                               capture_output=True, text=True, check=False)
        if queue.returncode == 0:
            queued = {re.split('[_.]', line.strip())[0] for line in queue.stdout.splitlines()}
            ids = {num for path in find_queue_files(root) for num in read(path).split()}
            if not ids & queued:
                return
        else:
            print('squeue failed, trying again:', queue.stderr.strip())
        time.sleep(60)

def last_error(logs):
    """Return the last unexpected error in the logs."""
    for log in reversed(logs):
        errors = [line.strip() for line in read(log).splitlines()
                  if ERROR.search(line) and not EXPECTED.search(line)]
        if errors:
            return log.name + ': ' + errors[-1][:200]
    return ''

def collect(queue_file):
    """Return the result and a message for the simulations with the given file of job ids."""
    prefix = queue_file.name[:-len('_queue_ids.txt')]
    logs = {num: sorted(queue_file.parent.glob(prefix + '_slurm_' + num + '_*.txt'),
                        key=lambda path: int(re.findall(r'\d+', path.name)[-1]))
            for num in read(queue_file).split()}
    result = read(queue_file.parent / (prefix + '_result.json'))
    if result:
        result = json.loads(result)
        # show errors that were recovered by a restart
        return result['status'], result['message'] or last_error([log for files in logs.values() for log in files])
    complete = [any('Simulation complete' in read(log) for log in files) for files in logs.values()]
    if complete and all(complete):
        return 'COMPLETE', ''
    message = '{} of {} jobs complete. '.format(sum(complete), len(complete))
    return 'DID NOT FINISH', message + last_error([log for files in logs.values() for log in files])

def main():
    """Launch, wait and report."""
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--root', type=Path, default=Path('..'), help='FEASST directory')
    parser.add_argument('--list', action='store_true', help='only print the scripts')
    parser.add_argument('--collect', action='store_true', help='only report the results of a previous run')
    parser.add_argument('--scratch', help='directory on the local disk of each node, for scripts with this option')
    args = parser.parse_args()
    root = args.root.expanduser().resolve()
    rows = list()
    if not args.collect:
        scripts = find_scripts(root, Path('plugins.txt').read_text().split())
        if args.list:
            print('\n'.join(str(script.relative_to(root)) for script in scripts))
            return
        for path in find_queue_files(root):
            path.unlink() # do not report the results of a previous run
        for script in scripts:
            message = launch(root, script, args.scratch)
            if message:
                rows.append(('FAIL', str(script.relative_to(root)), message))
        wait(root)
    for path in find_queue_files(root):
        status, message = collect(path)
        rows.append((status, str(path.relative_to(root))[:-len('_queue_ids.txt')], message))
    lines = ['{:15s} {} {}'.format(*row).rstrip() for row in rows]
    print('\n'.join(lines))
    failures = [line for line, row in zip(lines, rows) if row[0] not in GOOD]
    Path('launch_failures.txt').write_text(''.join(line + '\n' for line in failures))
    print(len(rows), 'results,', len(failures), 'failures')
    if not rows or failures:
        sys.exit(1)

if __name__ == '__main__':
    main()
