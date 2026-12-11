import os
import time
import statistics
from collections import OrderedDict, defaultdict

from Bio.PDB.MMCIF2Dict import MMCIF2Dict

from .utils import *

# Per-residue scores are computed with the same method as the "(VRS)" JSON files
# (bws_interpo/bws.py: median of the atom values of each residue), keeping the EMV header.
#  - MapQ: per-atom Q score in the B-factor column of the *__Q__map.pdb file
#  - DAQ: per-residue score in the _scipion_attributes section of outputStructure.cif
#         (spec "chain:resSeq"); the residue name is taken from _atom_site
# Both files come from the structure as imported in Scipion, whose chains are the mmCIF label_asym_id
# (residue numbers are already the author ones). 3DBionotes and the "(VRS)" JSON use the author chains
# (auth_asym_id), so the chains are renamed with the original atomic model (see _to_author_chains).


def _residue_medians(records):
    """
    records: iterable of (chain, resSeqName, resSeqNumber, value) in file order
    returns the EMV "chains" list with the median value per residue
    """
    chains = OrderedDict()
    for chain, resName, resNumber, value in records:
        residues = chains.setdefault(chain, OrderedDict())
        residues.setdefault(resNumber, [resName, []])[1].append(value)

    chains_data = []
    for chain, residues in chains.items():
        seqData = [{"resSeqName": resName,
                    "resSeqNumber": resNumber,
                    "scoreValue": statistics.median(values)}
                   for resNumber, (resName, values) in residues.items()]
        chains_data.append({"name": chain, "seqData": seqData})
    return chains_data


def _pdb_atom_records(pdb_file):
    """ (chain, resName, resSeq, Q) for every ATOM line; Q is in the B-factor column (61-66) """
    with open(pdb_file) as f:
        for line in f:
            if not line.startswith('ATOM'):
                continue
            try:
                value = float(line[60:66])
            except ValueError:
                continue
            yield line[21].strip(), line[17:20].strip(), int(line[22:26]), value


def _cif_attribute_records(cif_file, attr_name):
    """ (chain, resName, resSeq, value) for every _scipion_attributes row named attr_name """
    cif = MMCIF2Dict(cif_file)

    def as_list(key):
        v = cif.get(key, [])
        return v if isinstance(v, list) else [v]

    # residue names from the atomic model, indexed by author and label chain/number
    resNames = {}
    for key_chain, key_seq in (('_atom_site.label_asym_id', '_atom_site.label_seq_id'),
                               ('_atom_site.auth_asym_id', '_atom_site.auth_seq_id')):
        for chain, seq, comp in zip(as_list(key_chain), as_list(key_seq), as_list('_atom_site.label_comp_id')):
            resNames[(chain, seq)] = comp

    for name, spec, value in zip(as_list('_scipion_attributes.name'),
                                 as_list('_scipion_attributes.specifier'),
                                 as_list('_scipion_attributes.value')):
        if name != attr_name:
            continue
        try:
            chain, seq = spec.split('@')[0].split(':')
            yield chain, resNames.get((chain, seq), '?'), int(seq), float(value)
        except ValueError:
            continue


def _model_residues(model_file):
    """
    From the original atomic model (mmCIF): {(auth chain, auth residue number): residue name}
    and {label chain: auth chain}, for the ATOM records.
    """
    cif = MMCIF2Dict(model_file)

    def as_list(key):
        v = cif.get(key, [])
        return v if isinstance(v, list) else [v]

    residues = {}
    label_to_auth = {}
    for group, label_asym, auth_asym, auth_seq, comp in zip(as_list('_atom_site.group_PDB'),
                                                             as_list('_atom_site.label_asym_id'),
                                                             as_list('_atom_site.auth_asym_id'),
                                                             as_list('_atom_site.auth_seq_id'),
                                                             as_list('_atom_site.label_comp_id')):
        if group != 'ATOM':
            continue
        residues[(auth_asym, auth_seq)] = comp
        label_to_auth.setdefault(label_asym, auth_asym)
    return residues, label_to_auth


def _to_author_chains(records, model_file):
    """
    Rename each chain to its author chain (auth_asym_id) of the original model.
    A chain is renamed only if its residues (number and name) match the original model better
    under the author name than under its current name, so files that already use the author
    chains are kept as they are.
    """
    records = list(records)
    residues, label_to_auth = _model_residues(model_file)
    by_chain = defaultdict(set)
    for chain, resName, resNumber, _ in records:
        by_chain[chain].add((str(resNumber), resName))

    def matches(chain, chain_residues):
        return sum(1 for number, name in chain_residues if residues.get((chain, number)) == name)

    rename = {}
    for chain, chain_residues in by_chain.items():
        auth = label_to_auth.get(chain)
        if auth and auth != chain and matches(auth, chain_residues) > matches(chain, chain_residues):
            rename[chain] = auth
    if rename:
        logger.info('Chains renamed to the author ones: %s' % rename)
    return [(rename.get(chain, chain), resName, resNumber, value) for chain, resName, resNumber, value in records]


def get_chains_data(data_file, method, model_file=None):
    logger.info('Process data file %s ' % data_file)
    if method == 'DAQ':
        records = _cif_attribute_records(data_file, 'DAQ_score')
    else:
        records = _pdb_atom_records(data_file)
    if model_file and str(model_file).lower().endswith('.cif'):
        records = list(records)
        try:
            records = _to_author_chains(records, model_file)
        except Exception as e:
            logger.warning('Chains kept as in %s, could not read %s: %s' % (data_file, model_file, e))
    return _residue_medians(records)


def get_emv_data_header(emdbId, pdbId, method, proc_date):

    logger.info('Get EMV %s data header %s %s' % (method, emdbId, pdbId))
    emv_data = {}
    emv_data["resource"] = "EMV-%s-Scores" % method
    entry_data = {
        "volume_map": emdbId,
        "atomic_model": pdbId,
        "date": proc_date
    }
    source_data = {
        "method": "%s-Score" % method,
        "citation": "Sorzano C.O.S., Vilas J.L., Ramírez-Aportela E., et al. Image processing tools for the validation of CryoEM maps .Faraday Discuss., 2022,240, 210-227.",
        "doi": "doi.org/10.1039/D2FD00059H",
        "source":
        "https://biocomp.cnb.csic.es/EMValidationService/",
    }
    entry_data["source"] = source_data
    emv_data["entry"] = entry_data
    return emv_data


def convert_2_json(emdb_Id, pdbdb_Id, method, input_file, output_file, model_file=None):
    """
    method 'mapq': input_file is the *__Q__map.pdb written by MapQ
    method 'daq': input_file is the outputStructure.cif written by the DAQ protocol
    model_file: original atomic model (mmCIF, as downloaded) to use the author chains; if None
                or not an mmCIF file, the chains are kept as they are in input_file
    """
    if method.lower() == 'mapq':
        method = 'MapQ'
    elif method.lower() == 'daq':
        method = 'DAQ'
    else:
        print('Invalid method %s. Must be "mapq" or "daq"' % method)
        return
    print('%s: Convert %s to a EMV JSON file %s' % (method, input_file, output_file))

    proc_date = time.strftime('%Y-%m-%d',
                              time.gmtime(os.path.getmtime(input_file)))
    emv_data = get_emv_data_header(emdb_Id, pdbdb_Id, method, proc_date)
    emv_data["chains"] = get_chains_data(input_file, method, model_file=model_file)

    path = os.path.dirname(output_file)
    filename = os.path.basename(output_file)
    out_file = save_json(emv_data, path, filename)

    return out_file
