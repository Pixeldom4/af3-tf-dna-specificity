#!/usr/bin/env python3
"""
Minimal mmCIF atom_site reader for AlphaFold 3 model files.

Deliberately dependency-free. gemmi and biotite both read these files and
either would be fine, but P1 only needs atom names, residue names, chain ids
and coordinates, and adding a compiled dependency to a course project that
has to be reproducible on someone else's laptop is a poor trade.

Scope and limits, so this is not mistaken for a general parser:
  * reads the atom_site loop only, from the first data block
  * handles the quoted atom names AF3 emits for primed sugar atoms ("O5'"),
    which is the one piece of real CIF quoting that matters here
  * does not handle multi-line semicolon text fields, save frames, or
    multiple models in one file. AF3 writes one model per file, so none of
    those appear.
Anything unexpected raises rather than returning partial coordinates.
"""

import shlex

PROTEIN_RES = {
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
    "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
    "MSE", "SEC", "PYL",
}
DNA_RES = {"DA", "DC", "DG", "DT", "DU", "DI"}


class Atom:
    __slots__ = ("chain", "res_name", "res_seq", "name", "element", "xyz")

    def __init__(self, chain, res_name, res_seq, name, element, xyz):
        self.chain = chain
        self.res_name = res_name
        self.res_seq = res_seq
        self.name = name
        self.element = element
        self.xyz = xyz

    def __repr__(self):
        return f"<{self.chain}/{self.res_name}{self.res_seq}/{self.name}>"


def _split(line):
    """Split a CIF data line, respecting single and double quotes.

    Atom names like O5' are written "O5'" by AF3, so a naive split on
    whitespace keeps the quotes and every sugar atom silently stops matching
    the backbone atom set.
    """
    if "'" not in line and '"' not in line:
        return line.split()
    lex = shlex.shlex(line, posix=True)
    lex.whitespace_split = True
    lex.quotes = "\"'"
    lex.commenters = ""
    return list(lex)


def read_atoms(path):
    """Return a list of Atom for the atom_site loop of an AF3 mmCIF."""
    atoms = []
    with open(path) as fh:
        lines = fh.read().splitlines()

    i, n = 0, len(lines)
    while i < n:
        if lines[i].strip() != "loop_":
            i += 1
            continue
        j = i + 1
        tags = []
        while j < n and lines[j].lstrip().startswith("_"):
            tags.append(lines[j].strip())
            j += 1
        if not tags or not tags[0].startswith("_atom_site."):
            i = j
            continue

        col = {t.split(".", 1)[1]: k for k, t in enumerate(tags)}
        need = ["group_PDB", "label_atom_id", "label_comp_id", "type_symbol",
                "Cartn_x", "Cartn_y", "Cartn_z"]
        for key in need:
            if key not in col:
                raise ValueError(f"{path}: atom_site loop has no {key}")
        chain_key = ("auth_asym_id" if "auth_asym_id" in col else "label_asym_id")
        seq_key = ("auth_seq_id" if "auth_seq_id" in col else "label_seq_id")

        while j < n:
            line = lines[j]
            s = line.strip()
            if not s or s == "#" or s == "loop_" or s.startswith("_") or s.startswith("data_"):
                break
            f = _split(line)
            if len(f) != len(tags):
                raise ValueError(
                    f"{path}: atom_site row has {len(f)} fields, expected {len(tags)}")
            if f[col["group_PDB"]] in ("ATOM", "HETATM"):
                atoms.append(Atom(
                    f[col[chain_key]],
                    f[col["label_comp_id"]],
                    f[col[seq_key]],
                    f[col["label_atom_id"]],
                    f[col["type_symbol"]],
                    (float(f[col["Cartn_x"]]), float(f[col["Cartn_y"]]),
                     float(f[col["Cartn_z"]])),
                ))
            j += 1
        return atoms

    raise ValueError(f"{path}: no atom_site loop found")


def classify_chains(atoms):
    """chain id -> 'protein' | 'dna' | 'other', by residue name not chain letter."""
    kinds = {}
    for a in atoms:
        if a.res_name in PROTEIN_RES:
            k = "protein"
        elif a.res_name in DNA_RES:
            k = "dna"
        else:
            k = "other"
        prev = kinds.get(a.chain)
        if prev is None:
            kinds[a.chain] = k
        elif prev != k and k != "other":
            kinds[a.chain] = k
    return kinds


def residues(atoms):
    """Group into ordered (chain, res_seq, res_name, [atoms])."""
    out, seen = [], {}
    for a in atoms:
        key = (a.chain, a.res_seq)
        if key not in seen:
            seen[key] = len(out)
            out.append((a.chain, a.res_seq, a.res_name, []))
        out[seen[key]][3].append(a)
    return out
