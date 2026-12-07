#!/usr/bin/env python3
"""Standalone pure-stdlib verification suite for Space Dealer Study AS-030 (16 checks).
Requires only Python 3 standard library (zero external packages)."""
from __future__ import annotations

import csv
import hashlib
import json
import statistics
import struct
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent

FORBIDDEN = [
    "\u2014", " -- ", "RTX", "4070", "NVIDIA", "VRAM", "CUDA", "workstation",
    "paid API", "API spend", "$0.00", "local GPU", "16 GB", "PyTorch",
    "torch.bmm", "AstroCore", "AstroGuard", "GPUceratops", "WeirdZone",
    "Day-4", "H:\\Projects", "C:\\Users", "AppData", "/opt/zkgolf",
]


def check(name: str, ok: bool, detail: str, results: list) -> None:
    results.append((name, bool(ok), detail))
    status = "PASS" if ok else "FAIL"
    print(f"[{status}] {name}: {detail}")


def read_csv(rel: str) -> list[dict[str, str]]:
    with (ROOT / rel).open("r", encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh))


def png_dims(p: Path) -> tuple[int, int]:
    b = p.read_bytes()
    assert b[:8] == b"\x89PNG\r\n\x1a\n"
    return struct.unpack(">II", b[16:24])


def main() -> int:
    results: list[tuple[str, bool, str]] = []

    # 1. Required files present
    req = [
        "README.md", ".zenodo.json", "CITATION.cff", "LICENSE", "manifest.json",
        "verify_as030.py",
        "tables/as030_dual3d_88_audit.csv",
        "tables/as030_high_precision_29_rebound.csv",
        "tables/as030_single_vs_multiple_comparison.csv",
        "figures/fig1_dr4_mutual_inclination_and_omega_clamp.png",
        "figures/fig2_rebound_stability_raw_vs_unflipped.png",
        "figures/fig3_a0_rv_mass_inflation_and_clean_architectures.png",
    ]
    missing = [r for r in req if not (ROOT / r).is_file()]
    check("01_required_files", len(missing) == 0,
          f"{len(req) - len(missing)}/{len(req)} present (missing={missing})", results)

    # 2. Manifest SHA-256 integrity
    mf = json.loads((ROOT / "manifest.json").read_text(encoding="utf-8"))
    bad_hash = []
    for entry in mf.get("files", []):
        fp = ROOT / entry["path"]
        if not fp.is_file():
            bad_hash.append(f"{entry['path']}:missing")
            continue
        got = hashlib.sha256(fp.read_bytes()).hexdigest()
        if got != entry["sha256"]:
            bad_hash.append(f"{entry['path']}:mismatch")
    check("02_manifest_sha256", len(bad_hash) == 0 and len(mf.get("files", [])) >= 10,
          f"{len(mf.get('files', []))} files verified (bad={bad_hash})", results)

    # 3. High-resolution non-empty PNG figures
    fig_ok = True
    fig_info = []
    for rel in (
        "figures/fig1_dr4_mutual_inclination_and_omega_clamp.png",
        "figures/fig2_rebound_stability_raw_vs_unflipped.png",
        "figures/fig3_a0_rv_mass_inflation_and_clean_architectures.png",
    ):
        p = ROOT / rel
        w, h = png_dims(p)
        sz = p.stat().st_size
        fig_info.append(f"{p.name}={w}x{h} ({sz//1024}KB)")
        if w < 2400 or h < 1400 or sz < 150_000:
            fig_ok = False
    check("03_figures_highres", fig_ok, "; ".join(fig_info), results)

    # 4. 88 dual-3D audit row count & uniqueness
    a88 = read_csv("tables/as030_dual3d_88_audit.csv")
    ids88 = {r["source_id"] for r in a88}
    check("04_dual3d_88_count_unique", len(a88) == 88 and len(ids88) == 88,
          f"rows={len(a88)}, unique_source_ids={len(ids88)}", results)

    # 5. Exclusive [0, 180) argument_periastron clamping (0/176 > 180 deg)
    w1_vals = [float(r["w1_deg"]) for r in a88]
    w2_vals = [float(r["w2_deg"]) for r in a88]
    n_w_gt180 = sum(1 for v in w1_vals + w2_vals if v > 180.0)
    n_o_gt180 = sum(1 for r in a88 if float(r["O1_deg"]) > 180.0) + sum(1 for r in a88 if float(r["O2_deg"]) > 180.0)
    check("05_omega_clamping_zero_gt_pi", n_w_gt180 == 0 and n_o_gt180 == 80,
          f"w>180={n_w_gt180}/176 (max w1={max(w1_vals):.2f}, w2={max(w2_vals):.2f}), O>180={n_o_gt180}/176", results)

    # 6. Raw retrograde epidemic & 180-deg node-unflip collapse
    raw_im = [float(r["imut_raw_deg"]) for r in a88]
    unf_im = [float(r["imut_min_nodeflip_deg"]) for r in a88]
    n_raw_retro = sum(1 for v in raw_im if v > 90.0)
    n_unf_retro = sum(1 for v in unf_im if v > 90.0)
    med_raw = statistics.median(raw_im)
    med_unf = statistics.median(unf_im)
    hp_rows = [r for r in a88 if r["is_high_precision"] == "True"]
    n_hp_retro = sum(1 for r in hp_rows if float(r["imut_raw_deg"]) > 90.0)
    check("06_retrograde_collapse_nodeflip",
          n_raw_retro == 43 and n_unf_retro == 1 and len(hp_rows) == 29 and n_hp_retro == 19 and abs(med_raw - 85.59) < 0.05 and abs(med_unf - 46.13) < 0.05,
          f"all raw med={med_raw:.2f} deg ({n_raw_retro}/88 >90) -> unflipped med={med_unf:.2f} deg ({n_unf_retro}/88 >90); HP={n_hp_retro}/{len(hp_rows)} raw >90", results)

    # 7. 90-deg longitude_node bimodality trap (59/88 = 67.0%)
    n_bimod = sum(1 for r in a88 if r["is_node_bimodal_90deg"] == "True")
    gj876 = [r for r in a88 if r["source_name"] == "GJ 876"][0]
    check("07_node_bimodality_trap_90deg",
          n_bimod == 59 and float(gj876["a2_snr"]) > 180.0 and 85.0 <= float(gj876["O2_err_deg"]) <= 95.0,
          f"bimodal={n_bimod}/88 (67.0%), GJ 876 a2_snr={float(gj876['a2_snr']):.1f}, O2_err={float(gj876['O2_err_deg']):.2f} deg", results)

    # 8. Exact B <-> F Thiele-Innes transpose in single-vs-multiple comparison table
    comp = read_csv("tables/as030_single_vs_multiple_comparison.csv")
    by_coh = {r["cohort"]: r for r in comp}
    m1 = by_coh.get("RVCM_Multiple_Orbit1", {})
    m2 = by_coh.get("RVCM_Multiple_Orbit2", {})
    s1 = by_coh.get("RVCS_ExtRv_1K", {})
    r1 = by_coh.get("RVCM_ExtRv_1K", {})
    ok_ti = (
        len(comp) == 10
        and float(m1.get("ti_swap_match_pct", 0)) == 100.0
        and float(m2.get("ti_swap_match_pct", 0)) == 100.0
        and float(s1.get("ti_norm_match_pct", 0)) >= 98.0
        and float(r1.get("ti_norm_match_pct", 0)) == 100.0
        and int(s1.get("O_gt_pi_n", -1)) == 0
    )
    check("08_thiele_innes_bf_transpose", ok_ti,
          f"RVCM Mult swap match=100%/100% (med resid {m1.get('ti_swap_med_resid')}/{m2.get('ti_swap_med_resid')}); RVCS/RVCM-1K norm match={s1.get('ti_norm_match_pct')}%/{r1.get('ti_norm_match_pct')}%", results)

    # 9. Acceleration & Jerk linear-parameter column shift verified across single & multiple
    ok_shift = (
        float(by_coh["RVCS_Jerk_1K"]["ti_colshift_match_pct"]) == 100.0
        and float(by_coh["RVCM_Jerk_1K"]["ti_colshift_match_pct"]) == 100.0
        and float(by_coh["RVCS_Acceleration_1K"]["ti_colshift_match_pct"]) >= 85.0
        and float(by_coh["RVCM_Acceleration_1K"]["ti_colshift_match_pct"]) >= 70.0
        and float(by_coh["RVCS_Acceleration_1K"]["ti_norm_match_pct"]) == 0.0
    )
    check("09_accel_jerk_column_shift", ok_shift,
          f"Jerk shift=100%/100%, Accel shift={by_coh['RVCS_Acceleration_1K']['ti_colshift_match_pct']}%/{by_coh['RVCM_Acceleration_1K']['ti_colshift_match_pct']}% (0% normal TI match)", results)

    # 10. Astrometric wobble inflation & massive m3 runaways
    n_gt2 = sum(1 for r in a88 if float(r["a1_sini_over_a0rv1"]) > 2.0)
    by_nm88 = {r["source_name"]: r for r in a88}
    ok_inf = (
        n_gt2 == 48
        and float(by_nm88["iot Dra"]["m3_lower_mjup"]) > 5000.0
        and float(by_nm88["HD 72659"]["m3_lower_mjup"]) > 4400.0
        and float(by_nm88["HD 45364"]["a1_sini_over_a0rv1"]) > 6.5
        and float(by_nm88["HD 37124"]["a1_sini_over_a0rv1"]) > 11.9
    )
    check("10_wobble_inflation_and_m3_runaways", ok_inf,
          f"RVCM Mult >2x={n_gt2}/88 (54.5%); iot Dra m3={float(by_nm88['iot Dra']['m3_lower_mjup']):.1f}, HD 72659 m3={float(by_nm88['HD 72659']['m3_lower_mjup']):.1f} M_Jup", results)

    # 11. High-precision 29-system N-body table count & raw destruction rate
    nb = read_csv("tables/as030_high_precision_29_rebound.csv")
    n_raw_dest = sum(1 for r in nb if r["raw_outcome"] == "DESTROYED")
    n_raw_koz = sum(1 for r in nb if r["raw_outcome"] == "KOZAI_EXTREME_E")
    n_cop_stab = sum(1 for r in nb if r["cop_rv_outcome"] == "STABLE")
    check("11_nbody_29_destruction_census",
          len(nb) == 29 and n_raw_dest == 13 and n_raw_koz == 4 and n_cop_stab == 22,
          f"N={len(nb)}, RAW destroyed={n_raw_dest}/29 (44.8%) + Kozai={n_raw_koz}/29 (58.6% violent); Coplanar RV stable={n_cop_stab}/29 (75.9%)", results)

    # 12. Key N-body physical rescues (ups And, HD 113337, HD 45364, BD+20 2457)
    by_nb = {r["source_name"]: r for r in nb}
    ok_res = (
        by_nb["ups And"]["raw_status"] == "STAR_COLLISION"
        and by_nb["ups And"]["cop_rv_outcome"] == "STABLE"
        and by_nb["HD 113337"]["raw_status"] == "STAR_COLLISION"
        and by_nb["HD 113337"]["unf_outcome"] == "STABLE"
        and by_nb["HD 45364"]["raw_status"] == "STAR_COLLISION"
        and by_nb["HD 45364"]["cop_rv_outcome"] == "STABLE"
        and by_nb["BD+20 2457"]["raw_status"] == "EJECTED"
    )
    check("12_nbody_key_system_rescues", ok_res,
          f"ups And raw={by_nb['ups And']['raw_t_end_yr']}yr collision; HD 113337 raw={by_nb['HD 113337']['raw_t_end_yr']}yr -> unflipped STABLE; HD 45364 raw={by_nb['HD 45364']['raw_t_end_yr']}yr -> RV-coplanar STABLE", results)

    # 13. Surviving 14 clean 3D architectures & benchmark prograde systems
    clean = [r for r in a88 if r["is_clean_architecture"] == "True"]
    clean_names = {r["source_name"] for r in clean}
    req_clean = {"HD 128311", "HD 113538", "HD 168443", "nu Oph", "HD 200964", "HD 156279", "HD 125612", "ups And"}
    check("13_clean14_architectures",
          len(clean) == 14 and req_clean.issubset(clean_names) and "HD 37124" not in clean_names,
          f"Clean survivors={len(clean)}/88 (15.9%), all headline architectures present, inflated HD 37124 excluded", results)

    # 14. Headline resonant node-flip recoveries match expected angles
    ok_rec = (
        abs(float(by_nm88["nu Oph"]["imut_raw_deg"]) - 160.371) < 0.05
        and abs(float(by_nm88["nu Oph"]["imut_nodeflip_deg"]) - 18.516) < 0.05
        and abs(float(by_nm88["HD 200964"]["imut_raw_deg"]) - 175.060) < 0.05
        and abs(float(by_nm88["HD 200964"]["imut_mirror_nodeflip_deg"]) - 4.940) < 0.05
        and abs(float(by_nm88["HD 156279"]["imut_nodeflip_deg"]) - 10.308) < 0.05
    )
    check("14_headline_nodeflip_angles", ok_rec,
          f"nu Oph 160.37->18.52, HD 200964 175.06->4.94 (mirror+node), HD 156279 129.65->10.31 deg", results)

    # 15. Metadata JSON/CFF validity & LF line endings
    zj = json.loads((ROOT / ".zenodo.json").read_text(encoding="utf-8"))
    cff = (ROOT / "CITATION.cff").read_text(encoding="utf-8")
    crlf_files = [r for r in req if not r.endswith(".png") and b"\r\n" in (ROOT / r).read_bytes()]
    ok_meta = (
        "AS-030" in zj.get("title", "")
        and zj.get("license") == "MIT"
        and "Russell, Sean" in json.dumps(zj.get("creators", []))
        and "AS-030" in cff
        and len(crlf_files) == 0
    )
    check("15_metadata_and_lf_norm", ok_meta,
          f"title='{zj.get('title','')[:60]}...', crlf_files={crlf_files}", results)

    # 16. Strict publication hygiene (zero forbidden tokens / em-dashes / paths)
    leaks = []
    for rel in ("README.md", ".zenodo.json", "CITATION.cff", "LICENSE"):
        txt = (ROOT / rel).read_text(encoding="utf-8")
        for tok in FORBIDDEN:
            if tok in txt:
                leaks.append(f"{rel}:{repr(tok)}")
    check("16_publication_hygiene", len(leaks) == 0,
          f"zero forbidden tokens/em-dashes/paths across metadata and README (leaks={leaks})", results)

    n_pass = sum(1 for _, ok, _ in results if ok)
    print(f"\nSUMMARY: {n_pass}/{len(results)} PASS")
    return 0 if n_pass == len(results) else 1


if __name__ == "__main__":
    sys.exit(main())
