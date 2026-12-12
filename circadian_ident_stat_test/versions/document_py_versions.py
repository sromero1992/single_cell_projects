#!/usr/bin/env python3
# ============================================================================
# document_py_versions.py
# Document the Python and package versions used by TimeSCape (Python
# implementation + scRITMO comparison). Run from the repository ROOT, inside
# the environment you actually used (e.g. the scRITMO conda env):
#
#     python codes/versions/document_py_versions.py
#
# Writes into codes/versions/ :
#   py_key_versions.csv   package, version, installed  (curated list)
#   py_all_versions.csv   package, version             (full environment freeze)
#   py_environment.txt    interpreter + platform + key packages
# ============================================================================

import sys, os, csv, platform, datetime
from importlib import metadata

out_dir = os.path.join("codes", "versions")
os.makedirs(out_dir, exist_ok=True)

# Curated "key" packages (dist names). Absent ones are reported as not installed.
KEY = [
    "numpy", "scipy", "pandas", "scanpy", "anndata", "scikit-learn",
    "matplotlib", "statsmodels", "numba", "h5py", "tqdm",
    "leidenalg", "igraph", "python-igraph",
    "torch", "jax", "jaxlib", "pyro-ppl", "scritmo",
]

def ver(name):
    try:
        return metadata.version(name)
    except metadata.PackageNotFoundError:
        return None

# 1) curated key subset ------------------------------------------------------
key_path = os.path.join(out_dir, "py_key_versions.csv")
with open(key_path, "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["package", "version", "installed"])
    w.writerow(["python", platform.python_version(), True])
    for k in KEY:
        v = ver(k)
        w.writerow([k, v or "", v is not None])

# 2) full environment freeze -------------------------------------------------
seen = {}
for dist in metadata.distributions():
    try:
        n = dist.metadata["Name"]
        v = dist.version
    except Exception:
        continue
    if n and n not in seen:
        seen[n] = v
all_path = os.path.join(out_dir, "py_all_versions.csv")
with open(all_path, "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["package", "version"])
    for n, v in sorted(seen.items(), key=lambda x: x[0].lower()):
        w.writerow([n, v])

# 3) human-readable environment summary --------------------------------------
env_path = os.path.join(out_dir, "py_environment.txt")
with open(env_path, "w") as f:
    f.write("Generated: %s\n" % datetime.datetime.now())
    f.write("Python:    %s\n" % sys.version.replace("\n", " "))
    f.write("Executable:%s\n" % sys.executable)
    f.write("Platform:  %s\n\n" % platform.platform())
    f.write("Key packages:\n")
    for k in KEY:
        v = ver(k)
        if v:
            f.write("  %-16s %s\n" % (k, v))

print("Wrote:")
for p in (key_path, all_path, env_path):
    print("  ", p)
print()
print("python           %s" % platform.python_version())
for k in KEY:
    v = ver(k)
    if v:
        print("  %-16s %s" % (k, v))
