#!/usr/bin/env python3
"""Export ANARCI's germline tables and a set of numbered test sequences for SeqForge.

SeqForge numbers antibody variable domains with its own engine (no HMMER, no Python), so
it needs (1) the IMGT-gapped germline V and J sequences ANARCI aligns to, and (2) ANARCI's
own numbering of a range of sequences to check its engine against. Run this once, on a
machine where ANARCI works (Linux, macOS or WSL), and copy the output folder into the
project. SeqForge never runs ANARCI or this script.

Setup in WSL (Ubuntu):

    sudo apt update && sudo apt install -y hmmer python3-pip python3-venv
    python3 -m venv ~/anarci-env && source ~/anarci-env/bin/activate
    pip install biopython anarci        # or: conda install -c bioconda anarci

Run (from the SeqForge folder; WSL sees Windows drives under /mnt/c/...):

    python3 tools/anarci_export.py crates/seqforge-bio/data/anarci

Writes germlines.json and fixtures.json into that folder.
"""

import json
import os
import random
import sys

from anarci import number
from anarci.germlines import all_germlines

SCHEMES = ["imgt", "kabat", "chothia", "martin", "aho"]
CHAINS = ["H", "K", "L"]
SPECIES = ["human", "mouse"]
AMINO = "ACDEFGHIKLMNPQRSTVWY"
CDR3_AMINO = "ADEFGHIKLMNPQRSTVWY"  # no cysteine: it would confuse the conserved Cys 104
LEADER = "MGWSCIILFLVATATGVHS"
CONSTANT = {"H": "ASTKGPSVFPLAPSSKSTSGGTAALGCLVKDYFPEPVTVSWNSGALTSG", "K": "RTVAAPSVFIFPPSDEQLKSGTASVVCLLNNFYPREAKVQ", "L": "GQPKAAPSVTLFPPSSEELQANKATLVCLISDFYPGAVTVAWKADSSPVKAGVETTTPSKQSNNKYAASSYLSLTPEQWKSHRSYSCQVTHEGSTVEKTVAPTECS"}


def export_germlines(out_dir):
    out = {}
    for kind in ("V", "J"):
        out[kind] = {}
        for chain in CHAINS:
            by_species = all_germlines[kind].get(chain, {})
            out[kind][chain] = {sp: dict(genes) for sp, genes in by_species.items()}
    with open(os.path.join(out_dir, "germlines.json"), "w") as f:
        json.dump(out, f, separators=(",", ":"), sort_keys=True)
    return out


def ungapped(s):
    return s.replace("-", "").replace(".", "")


def insert_after_imgt(gapped, position, extra):
    """The ungapped V sequence with `extra` inserted after IMGT position `position`."""
    before = ungapped(gapped[:position])
    after = ungapped(gapped[position:])
    return before + extra + after


def build(rng, germ, kind_chain, species, gene, count):
    chain = kind_chain
    v = germ["V"][chain][species][gene]
    js = germ["J"][chain].get(species) or germ["J"][chain]["human"]
    out = []
    for _ in range(count):
        jname = rng.choice(sorted(js))
        j = js[jname]
        # V up to position 104 (the germline V ends around there), then a CDR3, then FR4.
        vseq = ungapped(v)
        mutate = rng.random() < 0.7
        if mutate:
            vseq = list(vseq)
            for i in range(len(vseq)):
                if rng.random() < 0.06 and vseq[i] not in "CW":
                    vseq[i] = rng.choice(AMINO.replace("C", ""))
            vseq = "".join(vseq)
        cdr3 = "".join(rng.choice(CDR3_AMINO) for _ in range(rng.choice([3, 5, 7, 9, 11, 12, 13, 14, 15, 17, 19, 22, 26, 31])))
        fr4 = ungapped(j[117:]) if len(j) > 117 else ungapped(j)
        seq = vseq + cdr3 + fr4
        kind = rng.random()
        if kind < 0.12:
            seq = insert_after_imgt(v, 30, "".join(rng.choice(AMINO) for _ in range(rng.choice([1, 2, 3, 5])))) + cdr3 + fr4
        elif kind < 0.24:
            seq = insert_after_imgt(v, 60, "".join(rng.choice(AMINO) for _ in range(rng.choice([1, 2, 4])))) + cdr3 + fr4
        elif kind < 0.30:
            seq = seq[rng.choice([1, 2, 3]):]
        elif kind < 0.40:
            seq = LEADER + seq + CONSTANT[chain][: rng.choice([10, 20, 40])]
        out.append((f"{species}_{chain}_{gene}_{jname}", seq))
    return out


def main():
    out_dir = sys.argv[1] if len(sys.argv) > 1 else "anarci_out"
    os.makedirs(out_dir, exist_ok=True)
    germ = export_germlines(out_dir)
    rng = random.Random(20260421)
    cases = []
    for species in SPECIES:
        for chain in CHAINS:
            genes = sorted(germ["V"][chain].get(species, {}))
            rng.shuffle(genes)
            for gene in genes[:40]:
                cases += build(rng, germ, chain, species, gene, 1)
    fixtures = []
    for name, seq in cases:
        entry = {"name": name, "seq": seq, "numbering": {}}
        ok = True
        for scheme in SCHEMES:
            try:
                numbering, chain_type = number(seq, scheme=scheme, allowed_species=SPECIES)
            except Exception:  # ANARCI could not number it in this scheme
                ok = False
                break
            if not numbering:
                ok = False
                break
            labels = []
            residues = []
            for (num, ins), aa in numbering:
                if aa == "-":
                    continue
                labels.append(f"{num}{ins.strip()}")
                residues.append(aa)
            entry["numbering"][scheme] = " ".join(labels)
            # AHo takes one residue more than the others for a light chain, so each scheme
            # has its own residues.
            entry.setdefault("residues", {})[scheme] = "".join(residues)
            entry["chain"] = chain_type
        if ok:
            entry["start"] = seq.find(entry["residues"]["imgt"])
            fixtures.append(entry)
    with open(os.path.join(out_dir, "fixtures.json"), "w") as f:
        json.dump(fixtures, f, separators=(",", ":"))
    print(f"germlines.json, and fixtures.json with {len(fixtures)} of {len(cases)} sequences, written to {out_dir}")


if __name__ == "__main__":
    main()
