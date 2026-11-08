"""Run a list of solver jobs with a fixed number of parallel worker processes.

usage: python tools/run_parallel.py <workers> <jobs.txt>
Each line of jobs.txt is the argument list for bin/torso.exe; stdout/stderr of job i
go to results/logs/job_<tag>.out|.log where <tag> is the first token after '#'.
"""
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
EXE = str(ROOT / "bin" / "torso.exe")


def main():
    workers = int(sys.argv[1])
    jobs = [l.strip() for l in Path(sys.argv[2]).read_text().split("\n") if l.strip()]
    (ROOT / "results" / "logs").mkdir(parents=True, exist_ok=True)
    running = []
    t0 = time.time()
    for i, job in enumerate(jobs):
        args, _, tag = job.partition("#")
        tag = tag.strip() or f"{i}"
        while len(running) >= workers:
            running = [p for p in running if p.poll() is None]
            time.sleep(0.2)
        out = open(ROOT / "results" / "logs" / f"job_{tag}.out", "w")
        err = open(ROOT / "results" / "logs" / f"job_{tag}.log", "w")
        running.append(subprocess.Popen([EXE] + args.split(), cwd=ROOT, stdout=out, stderr=err))
    for p in running:
        p.wait()
    print(f"{len(jobs)} jobs done in {time.time() - t0:.0f}s")


if __name__ == "__main__":
    main()
