"""Replay only #2201's code and regression corpus on the pinned dev.
Run inside an isolated checkout. The caller's index and all refs stay unchanged.
"""
from pathlib import Path
from tempfile import TemporaryDirectory
import hashlib
import json
import os
import re
import subprocess

DEV = '88b8b3302b20bdcb9ce6d51f45c7a0c9a741dcd7'
BASE = '795ade4e2ff16556950ee998287d7749c317b2c3'
PR = '02d4c9bc549ea0a0d9d487a8af76e7b5dd0b2e6c'
CONFLICT = re.compile(r'^<<<<<<< .*?\n(.*?)^\|{7} .*?\n(.*?)^=======\n(.*?)^>>>>>>> .*?\n', re.S | re.M)
BP = 'LOSAT/src/algorithm/blastp/'
out = Path('results')
out.mkdir(exist_ok=True)
audit = {'dev':DEV, 'merge_base':BASE, 'head':PR, 'files':{}, 'omitted':[]}


def git(*args, env=None):
    return subprocess.check_output(['git',*args], env=env)


def integrate(path, files, info):
    status = subprocess.run(['git','merge-file','-p','--diff3',*files], stdout=subprocess.PIPE)
    status.check_returncode() if status.returncode > 100 else None
    text = status.stdout.decode()
    count = len(CONFLICT.findall(text))
    assert status.returncode == count, (path,status.returncode,count)
    if not count:
        return text
    info['conflicts'] = count
    print(path, 'conflicts', count)
    if path == BP+'blast_engine/x_lookup_ahead_tests.rs':
        # The two-phase scheduler and its test harness changed together in #2201.
        # dev's signal-based waits for the old sequence of phases are inapplicable.
        info['resolution'] = 'PR scheduling tests for the PR scheduler'
        return files[2].read_text()
    answers = []
    def resolve(m):
        a,b,c = m.groups()
        n = len(answers)
        if path == BP+'blast_engine.rs':
            if n == 0:
                assert 'psiblast_ascii_pssms' in c
                answers.append('eligibility comment from PR')
                return c
            if n == 1:
                assert 'fn finding_after_drop' in a and 'fn seen_queries' in c
                answers.append('keep dev finding_after_drop; inline run-wide lookup in both closures')
                return a
            if n in (2,3):
                assert 'with_source(source)' in a and 'seen_queries(' in c
                # Keep dev's held_end restriction for PSSMs only. BLASTP blocks use
                # the full run with the existing per-batch holder filter downstream.
                answers.append('dev closure incl. PSSM source and held_end; add PR XRunQueries arm and known range')
                assert a.count('None => query_records.get(') == 1
                return a.replace('            None => query_records.get(',
                    '            // NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:256-292\n'
                    '            None if reports.x_run_queries.is_some() => reports.x_run_queries?.searched.get(query)?,\n'
                    '            None => query_records.get(').replace(
                    'let known = if all_queries.is_some() {',
                    'let known = if all_queries.is_some() || reports.x_run_queries.is_some() {')
        if path == BP+'blast_engine/database.rs' and not b:
            assert 'prefetch_blobs' in c and 'UTF8String' in a
            answers.append('PR no-replaced-title prefetch before dev UTF8 posting')
            return c+a
        if path == 'LOSAT/src/algorithm/common/database.rs' and not b:
            assert 'utf8_title_order_refusal' in a and 'prefetch_blobs' in c
            answers.append('retain dev UTF8 refusal and PR prefetch_blobs')
            return a+c
        if path == BP+'blast_engine/database_tests.rs':
            if not c and 'x_titles_allow_blocks' in a:
                answers.append('remove tests of deleted header pass')
                return ''
            if not b and 'BlockRecord' in c:
                answers.append('both dev taxonomy tests and PR mark/restore tests')
                return a+c
        raise ValueError((path, n, a[:80], c[:80]))
    resolved = CONFLICT.sub(resolve,text)
    info['resolution'] = answers
    return resolved


def main():
    with TemporaryDirectory() as d:
        env = dict(os.environ, GIT_INDEX_FILE=d+'/index')
        git('read-tree',DEV,env=env)
        files = [Path(d,name) for name in ('dev','base','pr')]
        changes = {}
        for line in git('diff','--name-status','--no-renames',BASE,PR).decode().splitlines():
            status, path = line.split('\t')
            if not (path.startswith('LOSAT/src/') or path.startswith('LOSAT/tests/')) or path.endswith(('.md','owner_sites.tsv')):
                audit['omitted'].append(path)
                continue
            assert status in ('A','M'), line
            target = Path(path)
            info = audit['files'][path] = {'change':status}
            pr = git('show',PR+':'+path)
            if status == 'M':
                dev = git('show',DEV+':'+path)
                assert target.read_bytes() == dev, 'Expected clean dev: '+path
                base = git('show',BASE+':'+path)
                if dev != base:
                    for f,content in zip(files,[dev,base,pr]):
                        f.write_bytes(content)
                    pr = integrate(path,files,info).encode()
            elif target.exists():
                assert target.read_bytes() == pr, 'Refusing add/add: '+path
            assert not re.search(rb'^(?:<<<<<<< |>>>>>>> |\|{7} )',pr,re.M),path
            if path == "LOSAT/src/seqdb/mod.rs":
                assert pr.count(b"utf8_claimed: bool,") == 1
                pr = pr.replace(b"utf8_claimed: bool,", b"utf8_claimed: u8,")
                info["compatibility"] = "retain all eight bits of dev UTF8 claim in PR mark/restore"
            info['sha256'] = hashlib.sha256(pr).hexdigest()
            changes[target] = pr
        for target, content in changes.items():
            target.parent.mkdir(exist_ok=True,parents=True)
            target.write_bytes(content)
        git('add','-f','--',*changes.keys(),env=env)
        patch = git('diff','--cached','--binary',DEV,'--','LOSAT',env=env)
        (out/'C-A.patch').write_bytes(patch)
        audit['patch_sha256'] = hashlib.sha256(patch).hexdigest()
        (out/'merge.json').write_text(json.dumps(audit,indent=2)+'\n')
        print('C-A.patch',len(changes),'files',audit['patch_sha256'])


if __name__ == '__main__':
    main()
