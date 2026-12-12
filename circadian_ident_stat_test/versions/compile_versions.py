#!/usr/bin/env python3
# ============================================================================
# compile_versions.py
# Merge the R and Python version manifests (and, optionally, a MATLAB one)
# into a single supplementary table. Run AFTER document_r_versions.R and
# document_py_versions.py, from the repository ROOT:
#
#     python codes/versions/compile_versions.py
#
# Reads from codes/versions/ (whatever exists):
#   r_package_versions.csv      (package, version, installed[, ...])
#   py_key_versions.csv         (package, version, installed)
#   matlab_versions.csv         (package, version)   <- optional; see note below
#
# Writes into codes/versions/ :
#   software_versions_combined.csv   language, package, version
#   ENVIRONMENT.md                   a formatted supplementary table
#
# MATLAB note: in MATLAB, run  v = ver;  then export name/version to
# codes/versions/matlab_versions.csv (header: package,version). A ready-made
# snippet is in this script's docstring at the bottom.
# ============================================================================

import os, csv, datetime

D = os.path.join("codes", "versions")

def read_csv(path):
    if not os.path.exists(path):
        return []
    with open(path, newline="") as f:
        return list(csv.DictReader(f))

def norm(rows, lang):
    """Return list of (language, package, version), skipping not-installed."""
    out = []
    for r in rows:
        pkg = (r.get("package") or "").strip()
        ver = (r.get("version") or "").strip()
        inst = r.get("installed")
        if not pkg:
            continue
        if inst is not None and str(inst).lower() in ("false", "0", ""):
            continue
        if not ver:
            continue
        out.append((lang, pkg, ver))
    return out

combined = []
combined += norm(read_csv(os.path.join(D, "r_package_versions.csv")), "R")
combined += norm(read_csv(os.path.join(D, "py_key_versions.csv")), "Python")
combined += norm(read_csv(os.path.join(D, "matlab_versions.csv")), "MATLAB")

# combined CSV ---------------------------------------------------------------
comb_path = os.path.join(D, "software_versions_combined.csv")
with open(comb_path, "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["language", "package", "version"])
    for row in combined:
        w.writerow(row)

# ENVIRONMENT.md -------------------------------------------------------------
md_path = os.path.join(D, "ENVIRONMENT.md")
by_lang = {}
for lang, pkg, ver in combined:
    by_lang.setdefault(lang, []).append((pkg, ver))

with open(md_path, "w") as f:
    f.write("# TimeSCape software environment\n\n")
    f.write("_Generated: %s_\n\n" % datetime.date.today().isoformat())
    if not combined:
        f.write("No manifests found. Run document_r_versions.R and "
                "document_py_versions.py first.\n")
    for lang in ("R", "Python", "MATLAB"):
        items = by_lang.get(lang)
        if not items:
            continue
        f.write("## %s\n\n" % lang)
        f.write("| Package | Version |\n|---|---|\n")
        for pkg, ver in items:
            f.write("| %s | %s |\n" % (pkg, ver))
        f.write("\n")

print("Wrote:")
print("  ", comb_path)
print("  ", md_path)
print("\n%d packages across %d languages." % (len(combined), len(by_lang)))

# ----------------------------------------------------------------------------
# MATLAB snippet to produce codes/versions/matlab_versions.csv:
#
#   v = ver;
#   T = table({v.Name}', {v.Version}', 'VariableNames', {'package','version'});
#   writetable(T, fullfile('codes','versions','matlab_versions.csv'));
#   fprintf('MATLAB: %s\n', version);
# ----------------------------------------------------------------------------
