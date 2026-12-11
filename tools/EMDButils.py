import os
import time
import requests
import urllib.request
import gzip
from bs4 import BeautifulSoup

def does_map_exist(emdbid):
    """
    Checks if a map exist in EMDB given an id
    """
    url_rest_api = 'https://www.ebi.ac.uk/emdb/api/entry/%s' % emdbid
    print("Checking if EMD-%s exists..." % emdbid)
    response = requests.get(url_rest_api)
    if response.status_code == 200:
        # Obsolete/withdrawn entries still answer 200 but have no map to download
        try:
            status = response.json()["admin"]["current_status"]["code"]["valueOf_"]
        except Exception:
            status = None
        if status and status != 'REL':
            return False, response.status_code, "EMD-%s is not released in EMDB (current status: %s)" % (emdbid, status)
        return True, response.status_code, response.text
    else:
        return False, response.status_code, response.text

def get_map_metadata(emdbid):
    """
    Returns the sampling, threshold and resolution from an EMDB map
    """
    url_rest_api = 'https://www.ebi.ac.uk/emdb/api/entry/%s' % emdbid
    print("Getting some EMD-%s metadata parameters (sampling, threshold and resolution) ..." % emdbid)
    sampling, threshold, resolution = None, None, None
    response = requests.get(url_rest_api)

    if response.status_code == 200:
        json_results = response.json()
        try:
            sampling = float(json_results["map"]["pixel_spacing"]["x"]["valueOf_"])
        except:
            pass
        try:
            threshold = float(json_results["map"]["contour_list"]["contour"][0]["level"])
        except:
            pass
        try:
            resolution = float(json_results["structure_determination_list"]["structure_determination"][0]["image_processing"][0]["final_reconstruction"]["resolution"]["valueOf_"])
        except:
            pass
    return sampling, threshold, resolution, response.status_code, response.text

def get_map_dimensions(emdbid):
    """
    Returns the map dimensions (col, row, sec), in voxels, from an EMDB map.
    Used to estimate how much memory is needed to import the map (see
    resourceManager.computeImportMemory).
    """
    url_rest_api = 'https://www.ebi.ac.uk/emdb/api/entry/%s' % emdbid
    print("Getting EMD-%s map dimensions..." % emdbid)
    col, row, sec = None, None, None
    response = requests.get(url_rest_api)

    if response.status_code == 200:
        json_results = response.json()
        try:
            dimensions = json_results["map"]["dimensions"]
            col = int(dimensions["col"])
            row = int(dimensions["row"])
            sec = int(dimensions["sec"])
        except:
            pass
    return col, row, sec

def has_halfmaps(emdbid):
    """
    Checks if an EMDB map has half-maps associated
    """
    url_rest_api = 'https://www.ebi.ac.uk/emdb/api/entry/supplement/%s' % emdbid
    print("Checking if EMD-%s has associated halfmaps in %s..." % (emdbid, url_rest_api))
    json_results = requests.get(url_rest_api).json()
    try:
        json_results['interpretation']['half_map_list']['half_map'][0]['file']
        json_results['interpretation']['half_map_list']['half_map'][1]['file']
    except KeyError:
        return False
    return True

# Mirrors with the same layout (structures/EMD-XXXXX/other/<file>). The EBI FTP
# may refuse connections under load (fix 022), so fall back to the wwPDB mirror.
HALFMAP_MIRRORS = [
    'https://ftp.ebi.ac.uk/pub/databases/emdb/structures/EMD-%s/other/%s',
    'https://files.wwpdb.org/pub/emdb/structures/EMD-%s/other/%s',
]


def _get_json_with_retries(url, attempts=5, timeout=60):
    """GET a JSON document retrying with exponential backoff (fix 022)."""
    last_error = None
    for attempt in range(attempts):
        try:
            response = requests.get(url, timeout=timeout)
            response.raise_for_status()
            return response.json()
        except (requests.RequestException, ValueError) as e:
            last_error = e
            wait = min(10 * 2 ** attempt, 120)
            print("Request to %s failed (%s). Retry %d/%d in %ds" % (url, e, attempt + 1, attempts, wait))
            time.sleep(wait)
    raise last_error


def _download_file(url, dest, timeout=120, chunk=1024 * 1024):
    """Streams url into dest and checks that the size matches Content-Length."""
    tmp = dest + '.part'
    with requests.get(url, stream=True, timeout=timeout) as response:
        response.raise_for_status()
        expected = response.headers.get('Content-Length')
        received = 0
        with open(tmp, 'wb') as f:
            for block in response.iter_content(chunk_size=chunk):
                f.write(block)
                received += len(block)
    if expected is not None and received != int(expected):
        os.remove(tmp)
        raise IOError("incomplete download: got only %d out of %s bytes" % (received, expected))
    os.replace(tmp, dest)


def download_file_with_mirrors(emdbid, map_gz_name, dest, rounds=4):
    """
    Downloads an EMDB 'other' file trying every mirror in each round, with
    exponential backoff between rounds (fix 022).
    """
    last_error = None
    for rnd in range(rounds):
        for template in HALFMAP_MIRRORS:
            map_url = template % (emdbid, map_gz_name)
            print('Downloading file from %s' % map_url)
            try:
                _download_file(map_url, dest)
                return
            except (requests.RequestException, IOError, OSError) as e:
                last_error = e
                print('Download failed (%s)' % e)
        wait = min(15 * 2 ** rnd, 180)
        print('All mirrors failed, round %d/%d. Retrying in %ds' % (rnd + 1, rounds, wait))
        time.sleep(wait)
    raise last_error


def download_emdb_halfmaps(emdbid, directory):
    """
    Downloads half-maps associated to an EMDB map
    """
    url_supplement_info_rest_api = 'https://www.ebi.ac.uk/emdb/api/entry/supplement/%s' % emdbid
    json_results = _get_json_with_retries(url_supplement_info_rest_api)
    half_maps = [json_results['interpretation']['half_map_list']['half_map'][0]['file'], json_results['interpretation']['half_map_list']['half_map'][1]['file']]

    print("Downloading associated halfmaps...")

    for map_gz_name in half_maps:
        map_name = map_gz_name.replace('.gz', '')
        noCompressName = os.path.join(directory, map_name)
        compressName = os.path.join(directory, map_gz_name)
        download_file_with_mirrors(emdbid, map_gz_name, compressName)
        gunzip(compressName, noCompressName)

    return half_maps

def has_atomicmodel(emdbid):
    """
    Returns the associated atomic model of an EMDB map
    """
    url_rest_api = 'https://www.ebi.ac.uk/emdb/api/entry/%s' % emdbid
    print("Checking if EMD-%s has an atomic model associated..." % emdbid)
    try:
        json_results = requests.get(url_rest_api).json()
        return json_results['crossreferences']['pdb_list']['pdb_reference'][0]['pdb_id']
    except:
        return None

def download_atomicmodel(pdbid, path):
    """
    Downloads an atomic model
    """
    url = 'https://files.rcsb.org/download/%s.cif' % pdbid
    print("Downloading atomic model %s..." % pdbid)
    response = requests.get(url, stream=True)
    if response.status_code == 200:
        cifpath = os.path.join(path, pdbid + '.cif')
        with open(cifpath, 'w') as fd:
            fd.write(response.text)
        return cifpath
    else:
        return None

def proper_map_axis_order(emdbid):
    """
    Checks if axis volume are ordered as x, y and z
    """
    url_rest_api = 'https://www.ebi.ac.uk/emdb/api/entry/%s' % emdbid
    print("Checking if EMD-%s axis map is ordered as x, y and z ..." % emdbid)
    try:
        json_results = requests.get(url_rest_api).json()
        fast = json_results['map']['axis_order']['fast'].lower()
        medium = json_results['map']['axis_order']['medium'].lower()
        slow = json_results['map']['axis_order']['slow'].lower()
        if fast == 'x' and medium == 'y' and slow == 'z':
            print("... yes it is.")
            return True
        else:
            print("... no it's not.")
            return False
    except:
        return False
    return True

def get_map_origin_xyz(fnMap):
    """
    Returns the (x, y, z) coordinates, in Angstroms, of the first voxel of a CCP4/MRC map, i.e. the
    origin shifts as Scipion uses them.

    The header fields NCSTART/NRSTART/NSSTART are given in column/row/section order, which is
    only x/y/z when MAPC/MAPR/MAPS = 1/2/3. Scipion's EMDB import (pwem fetch_emdb_map) takes the
    EMDB origin (col, row, sec) as if it were (x, y, z), so maps stored with another axis order
    (e.g. EMD-31078, MAPC/MAPR/MAPS = 3/2/1) end up shifted and the atomic model falls outside
    the map. Here the start values are permuted to x/y/z using MAPC/MAPR/MAPS.
    Returns None if the header cannot be interpreted.
    """
    import struct
    with open(fnMap, 'rb') as f:
        header = f.read(224)
    if len(header) < 224:
        return None
    for endian in ('<', '>'):
        mapcrs = struct.unpack(endian + '3i', header[64:76])
        if sorted(mapcrs) == [1, 2, 3]:
            break
    else:
        return None
    start = struct.unpack(endian + '3i', header[16:28])
    gridXYZ = struct.unpack(endian + '3i', header[28:40])
    cellXYZ = struct.unpack(endian + '3f', header[40:52])
    originXYZ = struct.unpack(endian + '3f', header[196:208])
    if any(g <= 0 for g in gridXYZ):
        return None
    samplingXYZ = [c / g for c, g in zip(cellXYZ, gridXYZ)]

    # MRC2014: the ORIGIN field (already in x, y, z and Angstroms) takes precedence when it is set
    if any(o != 0 for o in originXYZ) and not any(o != o for o in originXYZ):
        return tuple(float(o) for o in originXYZ)

    startXYZ = [0, 0, 0]
    for crsIdx, axis in enumerate(mapcrs):
        startXYZ[axis - 1] = start[crsIdx]
    return tuple(float(s * ts) for s, ts in zip(startXYZ, samplingXYZ))

def gunzip(gzpath, path):
    gzf = gzip.open(gzpath)
    f = open(path, 'wb')
    f.write(gzf.read())
    f.close()
    gzf.close()
    os.remove(gzpath)

def get_emdb_entries(output_file):
    """
    Gets all EMDB entries
    """
    url = 'https://ftp.ebi.ac.uk/pub/databases/emdb/structures/'
    response = requests.get(url)

    if response.status_code == 200:
        content = BeautifulSoup(response.content, 'html.parser')
        emdb_entries = content.find_all('a')

        with open(output_file, 'w') as output:
            output.writelines(('%s\n' % emdb_entry.get_text().replace('/','') for emdb_entry in emdb_entries if 'EMD-' in emdb_entry.get_text()))
    else:
        print('Error getting the page:', response.status_code)

def is_spa_entry(emdbid):
    """
    Checks if an EMDB entry was obtained using Single Particle Analysis method
    """
    url_rest_api = 'https://www.ebi.ac.uk/emdb/api/entry/%s' % emdbid
    print("Checking if EMD-%s was obtained using Single Particle Analysis method..." % (emdbid))
    json_results = requests.get(url_rest_api).json()
    try:
        method = json_results["structure_determination_list"]["structure_determination"][0]["method"]
        if method == 'singleParticle':
            return True
        else:
            return False
    except:
        return False

def check_entry_level(emdb_entries_input_file, level1_output_file, levelA_output_file, failures_output_file):
    """
    Checks which EMDB entry has half-maps (level 1) and atomic model associated (level A)
    """
    with open(emdb_entries_input_file, 'r') as input:
        emdb_entries = [emdb_entry.strip() for emdb_entry in input.readlines()]

    level1_entries = []
    levelA_entries = []
    failures = []

    for emdb_entry in emdb_entries:
        try:
            if has_halfmaps(emdb_entry):
                level1_entries.append(emdb_entry)
            if has_atomicmodel(emdb_entry):
                levelA_entries.append(emdb_entry)
        except:
            failures.append(emdb_entry)

    with open(level1_output_file, 'w') as output:
        output.writelines('%s\n' % level1_entry for level1_entry in level1_entries)
    with open(levelA_output_file, 'w') as output:
        output.writelines('%s\n' % levelA_entry for levelA_entry in levelA_entries)
    with open(failures_output_file, 'w') as output:
        output.writelines('%s\n' % failure for failure in failures)

def format_EMDB_list(list_unsorted):
    """
    Formats a list with EMDB entries to have the 'EMDB-xxxx' pattern
    """
    list_sorted = []
    for entry in list_unsorted:
        entry_str = f"EMD-{entry:04d}"
        list_sorted.append(entry_str)
    return list_sorted

def get_subsets(levelO_input_file, level1_input_file, levelA_input_file, level0notAnot1_output_file, level0Anot1_output_file, level01AnotA_output_file, level01A_output_file):
    """
    Creates several lists:
        - Level 0 - Level 1 - Level A: Entries with map but without half-maps and atomic model
        - (Level 0 & Level A) - Level 1: Entries with map and atomic model but without half-maps
        - (Level 0 & Level 1) - Level A:: Entries with map and half-maps but without atomic model
        - Level 0 & Level 1 & Level A: Entries with maps, half-maps and atomic model
    """
    with open(levelO_input_file, 'r') as input:
        level0_entries = [emdb_entry.strip() for emdb_entry in input.readlines()]
    with open(level1_input_file, 'r') as input:
        level1_entries = [emdb_entry.strip() for emdb_entry in input.readlines()]
    with open(levelA_input_file, 'r') as input:
        levelA_entries = [emdb_entry.strip() for emdb_entry in input.readlines()]

    level0notAnot1_entries = list(set(level0_entries) - set(levelA_entries) - set(level1_entries))
    level0notAnot1_entries_sorted = [int(entry.replace('EMD-', '')) for entry in level0notAnot1_entries]
    level0notAnot1_entries_sorted.sort()
    level0notAnot1_entries_sorted_formatted = format_EMDB_list(level0notAnot1_entries_sorted)

    level0Anot1_entries = list((set(level0_entries) & set(levelA_entries)) - set(level1_entries))
    level0Anot1_entries_sorted = [int(entry.replace('EMD-', '')) for entry in level0Anot1_entries]
    level0Anot1_entries_sorted.sort()
    level0Anot1_entries_sorted_formatted = format_EMDB_list(level0Anot1_entries_sorted)

    level01notA_entries = list((set(level0_entries) & set(level1_entries)) - set(levelA_entries))
    level01notA_entries_sorted = [int(entry.replace('EMD-', '')) for entry in level01notA_entries]
    level01notA_entries_sorted.sort()
    level01notA_entries_sorted_formatted = format_EMDB_list(level01notA_entries_sorted)

    level01A_entries = list(set(level0_entries) & set(levelA_entries) & set(level1_entries))
    level01A_entries_sorted = [int(entry.replace('EMD-', '')) for entry in level01A_entries]
    level01A_entries_sorted.sort()
    level01A_entries_sorted_formatted = format_EMDB_list(level01A_entries_sorted)

    with open(level0notAnot1_output_file, 'w') as output:
        output.writelines('%s\n' % entry for entry in level0notAnot1_entries_sorted_formatted)
    with open(level0Anot1_output_file, 'w') as output:
        output.writelines('%s\n' % entry for entry in level0Anot1_entries_sorted_formatted)
    with open(level01AnotA_output_file, 'w') as output:
        output.writelines('%s\n' % entry for entry in level01notA_entries_sorted_formatted)
    with open(level01A_output_file, 'w') as output:
        output.writelines('%s\n' % entry for entry in level01A_entries_sorted_formatted)
