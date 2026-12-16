"""Run the file gate and the module build; retain the exact compiler output and source hash."""
import datetime
import hashlib
import os
import pathlib
import shutil
import subprocess
import sys

sys.stdout.reconfigure(encoding="utf-8")
sys.stderr.reconfigure(encoding="utf-8")

root = pathlib.Path(__file__).resolve().parent
workspace = root.parent.parent
output = workspace / "outputs" / "lean-fpt"
source = output / "FirstPassageGompertz.lean"
mathlib = root / "mathlib4-4.24.0"
bin_dir = root / "lean-4.24.0-windows" / "bin"
env = dict(os.environ)
env["PATH"] = str(bin_dir) + os.pathsep + env.get("PATH", "")
env["MATHLIB_CACHE_DIR"] = str(root / "cache")
log = ["Verification UTC: " + datetime.datetime.now(datetime.timezone.utc).isoformat(),
       "Source SHA256: " + hashlib.sha256(source.read_bytes()).hexdigest(),
       "Mathlib source tag: v4.24.0"]

def run(args):
    print("RUN", subprocess.list2cmdline(args), flush=True)
    result = subprocess.run(args, cwd=mathlib, env=env, capture_output=True,
                            text=True, encoding="utf-8", errors="replace")
    log.extend(["\nCOMMAND: " + subprocess.list2cmdline(args),
                "EXIT CODE: " + str(result.returncode), result.stdout, result.stderr])
    (output / "verification.log").write_text("\n".join(log), encoding="utf-8")
    print(result.stdout, end="", flush=True)
    print(result.stderr, end="", file=sys.stderr, flush=True)
    if result.returncode:
        sys.exit(result.returncode)

run([str(bin_dir / "lean.exe"), "--version"])
run([str(bin_dir / "lake.exe"), "env", "lean", str(source)])
target = mathlib / "Mathlib" / source.name
shutil.copy2(source, target)
run([str(bin_dir / "lake.exe"), "build", "Mathlib.FirstPassageGompertz"])
print("ALL LOCAL VERIFICATION GATES PASSED", flush=True)
