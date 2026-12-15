#!/usr/bin/env python3
"""
Assemble frozen _WORK/03_results/master_results.json, _WORK/06_verification/raw_data_sha256.json,
python_requirements.lock, and r_session_info.txt.
"""
import hashlib
import json
import subprocess
from datetime import datetime, timezone
from pathlib import Path

BASE_DIR = Path(__file__).resolve().parents[2]
RAW_DIR = BASE_DIR / "_WORK" / "01_raw_data"
RES_DIR = BASE_DIR / "_WORK" / "03_results"
VER_DIR = BASE_DIR / "_WORK" / "06_verification"
VER_DIR.mkdir(parents=True, exist_ok=True)


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for ch in iter(lambda: f.read(1 << 20), b""):
            h.update(ch)
    return h.hexdigest()


def main():
    m13 = json.loads((RES_DIR / "module1to3_rcts_meta_ni.json").read_text(encoding="utf-8"))
    m4 = json.loads((RES_DIR / "module4_realworld_tef.json").read_text(encoding="utf-8"))
    m5 = json.loads((RES_DIR / "module5_metabric_competing_risks.json").read_text(encoding="utf-8"))
    manifest = json.loads((RAW_DIR / "DATA_MANIFEST.json").read_text(encoding="utf-8"))

    # Verify all 6 frozen raw files byte-for-byte
    sha_records = []
    for item in manifest["files"]:
        fp = RAW_DIR / item["relative_path"]
        actual = sha256_file(fp)
        assert actual == item["sha256"], f"SHA-256 mismatch on {fp}"
        sha_records.append({
            "relative_path": item["relative_path"],
            "bytes": fp.stat().st_size,
            "sha256": actual,
            "source_url": item["source_url"],
            "role": item["role"],
            "verified": True,
        })

    sha_doc = {
        "topic_id": "study",
        "article": "Study",
        "verified_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "total_raw_files": len(sha_records),
        "total_bytes": sum(r["bytes"] for r in sha_records),
        "files": sha_records,
    }
    (VER_DIR / "raw_data_sha256.json").write_text(json.dumps(sha_doc, indent=2), encoding="utf-8")
    (RES_DIR / "raw_data_sha256.json").write_text(json.dumps(sha_doc, indent=2), encoding="utf-8")

    # Assemble master_results.json (strip bulky curves from top-level summary? Keep curves inside module5 for plotting!)
    master = {
        "metadata": {
            "topic_id": "study",
            "article": "Study",
            "target_journal": "JAMA Oncology",
            "generated_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
            "protocol_version": "v1.1 estimand audit",
            "firewalls": {
                "single_arm_lumina_excluded_from_rct_pool": True,
                "intensification_rni_trials_excluded": ["EORTC 22922", "NCIC MA.20"],
                "omission_trial_b51_retained": True,
                "three_tracks_strictly_separated": True,
                "zero_fabricated_km_digitization": True,
                "scanb_patient_level_deduplicated": True,
                "eight_year_risks_not_pooled_as_ten_year": True,
                "count_derived_hazard_ratios_not_in_primary_pool": True,
                "nonmonotonic_cumulative_incidence_excluded_from_late_increment": True,
                "stage_iv_excluded_from_deescalation_eligibility": True,
                "senomac_included_in_eligibility_union": True,
                "undated_radiotherapy_contrast_not_estimated": True,
            },
        },
        "module1to3_rcts_meta_ni": m13,
        "module4_realworld_tef": m4,
        "module5_metabric_competing_risks": m5,
    }
    (RES_DIR / "master_results.json").write_text(json.dumps(master, indent=2), encoding="utf-8")

    # Capture environment lock files
    py_bin = "python3"
    pip_freeze = subprocess.check_output([py_bin, "-m", "pip", "freeze"], text=True)
    (VER_DIR / "python_requirements.lock").write_text(pip_freeze, encoding="utf-8")

    r_info = subprocess.check_output(
        ["/opt/homebrew/bin/Rscript", "-e",
         "library(survival); library(cmprsk); library(jsonlite); capture.output(sessionInfo()) |> cat(sep='\\n')"],
        env={"R_LIBS_USER": ".", "PATH": "/opt/homebrew/bin:/usr/bin:/bin"},
        text=True,
    )
    (VER_DIR / "r_session_info.txt").write_text(r_info, encoding="utf-8")

    print(f"master_results.json written ({(RES_DIR / 'master_results.json').stat().st_size:,} bytes)")
    print(f"raw_data_sha256.json written ({len(sha_records)} files verified)")
    print("python_requirements.lock and r_session_info.txt captured.")


if __name__ == "__main__":
    main()
