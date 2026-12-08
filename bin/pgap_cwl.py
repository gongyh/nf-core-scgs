#!/usr/bin/env python3

"""Run PGAP TaxCheck and annotation inside the PGAP container."""

import json
import shutil
import subprocess
import sys
import tempfile
import xml.etree.ElementTree as ET
from pathlib import Path


def run_cwl(workflow, job, outdir):
    outdir.mkdir()
    log = outdir / "cwltool.log"
    with log.open("w") as stream:
        result = subprocess.run(
            [
                "cwltool",
                "--no-container",
                "--timestamps",
                "--disable-color",
                "--preserve-entire-environment",
                "--outdir",
                str(outdir),
                f"/pgap/pgap/{workflow}.cwl",
                str(job),
            ],
            stdout=stream,
            stderr=subprocess.STDOUT,
            check=False,
        )
    return result.returncode, log


def write_submol(path, organism):
    path.write_text(
        f"organism:\n    genus_species: {json.dumps(organism)}\n"
        "authors:\n"
        "    - author:\n"
        "        first_name: Firstname\n"
        "        last_name: Lastname\n"
        "contact_info:\n"
        "    first_name: Firstname\n"
        "    last_name: Lastname\n"
        "    email: Email@address.net\n"
        "    organization: Organization\n"
        "    department: Department\n"
        "    phone: 301-555-0245\n"
        "    street: 100 Street St\n"
        "    city: City\n"
        "    state: MD\n"
        "    postal_code: '12345'\n"
        "    country: USA\n",
        encoding="utf-8",
    )


def main(genome, data, organism, destination):
    run_dir = Path(tempfile.mkdtemp(prefix="pgap.", dir=Path.cwd()))
    submol = run_dir / "submol.yaml"
    job = run_dir / "input.json"
    write_submol(submol, organism)
    job.write_text(
        json.dumps(
            {
                "fasta": {"class": "File", "location": genome.resolve().as_uri()},
                "submol": {"class": "File", "location": submol.as_uri()},
                "supplemental_data": {"class": "Directory", "location": data.resolve().as_uri()},
                "ignore_all_errors": True,
                "report_usage": False,
            }
        ),
        encoding="utf-8",
    )

    taxcheck_dir = run_dir / "taxcheck"
    status, log = run_cwl("taxcheck", job, taxcheck_dir)
    report = taxcheck_dir / "ani-tax-report.xml"
    prediction = ET.parse(report).find(".//predicted-taxid") if report.is_file() else None
    species = prediction.get("org-name") if prediction is not None and prediction.get("confidence") == "HIGH" else None

    if not species:
        if report.is_file():
            reason = "TaxCheck found no high-confidence species match"
        elif status and "Unknown organism" in log.read_text(errors="replace"):
            reason = "TaxCheck did not recognize the input organism"
        else:
            sys.exit(f"PGAP TaxCheck did not produce an ANI report (exit status {status}). See {log}")
        print(f"{reason}. Using the fallback annotator.")
        shutil.copyfile(genome, "pgap_fallback.fna")
        return

    if status:
        sys.exit(f"PGAP TaxCheck failed with exit status {status}. See {log}")

    write_submol(submol, species)
    print(f"PGAP TaxCheck identified {species}")
    annotation = run_dir / "annotation"
    status, log = run_cwl("pgap", job, annotation)
    if status:
        sys.exit(f"PGAP annotation failed with exit status {status}. See {log}")
    for name in ("annot.gbk", "annot.gff"):
        output = annotation / name
        if not output.is_file() or output.stat().st_size == 0:
            sys.exit(f"PGAP did not produce {name}. See {log}")
    (annotation / "annot.faa").touch(exist_ok=True)
    for path in taxcheck_dir.glob("ani-tax-report.*"):
        shutil.copy2(path, annotation)
    shutil.copy2(taxcheck_dir / "cwltool.log", annotation / "taxcheck.log")
    annotation.rename(destination)


if __name__ == "__main__":
    main(Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3], Path(sys.argv[4]))
