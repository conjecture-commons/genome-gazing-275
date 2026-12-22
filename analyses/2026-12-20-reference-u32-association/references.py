"""Get the public profile HMMs and experimental protein references."""

import argparse
import gzip
import hashlib
import io
import time
from pathlib import Path
from urllib.request import urlopen

import pyhmmer

PROFILES = {
    "PF08491": "SE",
    "PF13243": "SQHop_cyclase_C",
    "PF04116": "FA_hydroxylase",
    "PF01136": "Peptidase_U32",
    "PF01817": "CM_2",
    "PF00793": "DAHP_synth_1",
}
REFS = {
    "B7FXW1": "AltSQE",
    "P45527": "UbiU",
    "P45475": "UbiV",
    "P76403": "TrhP",
    "P76104": "RlhA",
}


def retrieve(url: str) -> bytes:
    for attempt in range(3):
        try:
            with urlopen(url, timeout=40) as response:
                data = response.read()
            if data.startswith(b"\x1f\x8b"):
                return gzip.decompress(data)
            return data
        except OSError:
            if attempt == 2:
                raise
            time.sleep(3)
    raise RuntimeError(url)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache", type=Path)
    d = parser.parse_args().cache
    d.mkdir(exist_ok=True, parents=True)
    checks = []
    for accession, name in {**PROFILES, **REFS}.items():
        pf = accession in PROFILES
        path = d / (accession + (".hmm" if pf else ".faa"))
        url = (
            "https://www.ebi.ac.uk/interpro/api/entry/pfam/"
            + accession
            + "/?annotation=hmm"
            if pf
            else "https://rest.uniprot.org/uniprotkb/" + accession + ".fasta"
        )
        data = path.read_bytes() if path.exists() else retrieve(url)
        if pf:
            with pyhmmer.plan7.HMMFile(io.BytesIO(data)) as fh:
                h = fh.read()
                print(h.name, h.accession, flush=True)
                if name not in str(h.name) or accession not in str(h.accession):
                    raise ValueError(url)
        elif (
            not data.startswith(b">") or accession.encode() not in data.splitlines()[0]
        ):
            raise ValueError(url)
        path.write_bytes(data)
        checks.append(hashlib.sha256(data).hexdigest() + "  " + path.name)
        time.sleep(0.4)
    (d / "references.sha256").write_text("\n".join(checks) + "\n")


if __name__ == "__main__":
    main()
