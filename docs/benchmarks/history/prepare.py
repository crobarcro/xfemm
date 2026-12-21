"""Adapt a clean pre-instancing worktree. Only the benchmark worktree is edited."""
import argparse
from pathlib import Path
import subprocess

BASE = "132515315c8e9491d2995bc8d17cc7107dbb7620"
AGE = "5233272ff68cbc7d2b30dfd92c7fe88d44f53ace"
POST = "a98202d04d21bc2cc360121bf8eb7b67b2e44519"
PCG = "f67f34b809947481dc3f40dd9806fe32cdd9eb51"


def prepare(root, fixed):
    def git(*args):
        return subprocess.check_output(["git", "-C", root, *args])

    if git("rev-parse", "HEAD").decode().strip() != BASE or git("status", "--porcelain"):
        raise ValueError("use a new detached worktree at " + BASE)
    src = root / "cfemm"
    # Current pinned Tangle provides multiple overloads of the original file API.
    path = src / "fmesher/TangleMesherBackend.cpp"
    path.write_text(path.read_text().replace("Engine(tangle_mesh_fem)",
                    "Engine(static_cast<int (*)(const std::string &, ::Mesh &)>(tangle_mesh_fem))"))
    if fixed:
        for name in ("CAirGapElement.cpp", "CAirGapElement.h"):
            (src / "libfemm" / name).write_bytes(git("show", AGE + ":cfemm/libfemm/" + name))
        path = src / "fsolver/FSolverAnalysisBackend.cpp"
        s = path.read_text()
        start = s.index("            if (gap.InnerAngle")
        stop = s.index("            ++m_couplingRegenerations;", start)
        path.write_text(s[:start] + """            if (gap.positionRings(entry.second.innerAngle, entry.second.outerAngle))
    """ + s[stop:])
        # Only the solved circuit mapping. Retain the original system-based FPProc interface.
        path = src / "fpproc/InMemorySolution.cpp"
        s = '#include "CCircuit.h"\n' + path.read_text()
        ref = git("show", POST + ":cfemm/fpproc/InMemorySolution.cpp").decode()
        a = ref.index("    // The first solver entries")
        b = ref.index("    const double centimetresPerSourceUnit", a)
        s = s.replace("    circproplist = solver.circproplist;\n\n", ref[a:b])
        path.write_text(s[:s.index("    for (std::size_t i = 0; i < blocklist.size();")] +
                        ref[ref.index("    for (auto &label : blocklist)"):])
        # This linked-row revision also contains the earlier homogeneous RHS and
        # initial-residual checks. Keep the old ABI without the optional counter.
        linked = git("show", PCG + ":cfemm/libfemm/spars.cpp")
        linked = linked.replace(b", int *iterations)", b")")
        for n, line in ((4, b"*iterations = 0;"), (8, b"++*iterations;")):
            linked = linked.replace(n * b" " + b"if (iterations)\r\n    " + n * b" " + line + b"\r\n", b"")
        if b"*iterations" in linked or b"PackedRows" in linked:
            raise ValueError("unexpected historical PCG source")
        (src / "libfemm/spars.cpp").write_bytes(linked)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("root", type=Path)
    cli.add_argument("--fixed", action="store_true")
    args = cli.parse_args()
    prepare(args.root, args.fixed)
