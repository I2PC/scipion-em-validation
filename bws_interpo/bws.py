import json
import datetime
import itertools
import statistics

from collections import namedtuple

Atom = namedtuple("Atom", ["name", "res_seq_name",
                  "res_seq_number", "chain", "value"])


def read_atoms(input_path):
    """
    Atoms (ATOM records only) of a <protocol>.atom.pdb or <protocol>.atom.cif written by
    xmipp_pdb_label_from_volume; the value is in the occupancy column.
    """
    if str(input_path).endswith(".cif"):
        return _read_atoms_cif(input_path)
    atoms = []
    with open(input_path) as file:
        for line in file:
            if not line.startswith("ATOM"):
                continue
            atoms.append(Atom(line[12:16].strip(),
                              res_seq_name=line[17:20].strip(),
                              res_seq_number=int(line[22:26]),
                              chain=line[21],
                              value=float(line[54:60].strip())))
    return atoms


def _read_atoms_cif(input_path):
    from Bio.PDB.MMCIF2Dict import MMCIF2Dict
    cif = MMCIF2Dict(str(input_path))
    # xmipp writes '.' in auth_comp_id / auth_atom_id: use the label names, author chain and number
    columns = [cif["_atom_site." + k] for k in
               ("group_PDB", "label_atom_id", "label_comp_id", "auth_seq_id", "auth_asym_id", "occupancy")]
    return [Atom(atom_name, res_seq_name=comp, res_seq_number=int(seq), chain=chain, value=float(value))
            for group, atom_name, comp, seq, chain, value in zip(*columns) if group == "ATOM"]


def save_for_bws(input_path, output_path, emd_entry, pdb_entry, *, title):
    chains_dict = {}
    for atom in read_atoms(input_path):
        chains_dict.setdefault(atom.chain, []).append(atom)

    chains = []
    for name, values in chains_dict.items():
        sequence = [
            {
                "resSeqName": v.res_seq_name,
                "resSeqNumber": v.res_seq_number,
                "scoreValue": v.value,
            }
            for v in values
        ]

        grouped_seq = []
        for _, g in itertools.groupby(sequence, key=lambda x: x["resSeqNumber"]):
            g = list(g)
            avg = statistics.median([e["scoreValue"] for e in g])
            grouped_seq.append(
                {
                    "resSeqName": g[0]["resSeqName"],
                    "resSeqNumber": g[0]["resSeqNumber"],
                    "scoreValue": avg,
                }
            )

        chain = {"name": name, "seqData": grouped_seq}

        chains.append(chain)

    outputs = {
        "resource": f"{title} (VRS)",
        "entry": {
            "volume_map": emd_entry,
            "atomic_model": pdb_entry,
            "date": datetime.date.today().isoformat(),
        },
        "chains": chains,
    }

    with open(output_path, "w") as f:
        json.dump(outputs, f)
