# 12. REPORT
# =============================================================================


from refit import *  # noqa: F401,F403
def write_report(path: str, src: str, before, after_a, results: List[PhaseResult]) -> None:
    L = [
        "=" * 78,
        "refit.py — REPORT",
        "=" * 78,
        f"Source   : {src}",
        f"Date     : {time.strftime('%Y-%m-%d %H:%M:%S')}",
        "",
        "--- PHASE A ---------------------------------------------------------",
        f"  faces    : {before['faces']:,}  ->  {after_a['faces']:,}",
        f"  edges    : {before['edges']:,}  ->  {after_a['edges']:,}",
        f"  vertices : {before['verts']:,}  ->  {after_a['verts']:,}",
    ]
    for name, res in results:
        L += [
            "",
            f"--- PHASE {name} " + "-" * (65 - len(name)),
            f"  regions converted  : {res.n_ok} / {len(res.regions)}",
            f"  faces              : {res.faces_before:,} -> {res.faces_after:,}",
            f"  free edges         : {res.free_before} -> {res.free_after}",
            f"  volume             : {res.vol_before:.4f} -> {res.vol_after:.4f} mm3",
            f"  max tolerance      : {res.max_tol:.2e} mm",
            f"  time               : {res.seconds:.1f} s",
            "",
        ]
        for k, R in enumerate(res.regions):
            L.append(f"  {k:>3}  {R.label()}  rms {R.rms:.1e}  max {R.max_res:.1e}  {R.status}" + (f"  [{R.note}]" if R.note and R.status == "OK" else ""))
    L.append("")
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("\n".join(L))
    Log.ok(f"Report: {path}")

