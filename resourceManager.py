import os
import time
import json
import glob
import gzip
import struct
import subprocess
from pyworkflow.object import Boolean
from pyworkflow.protocol.constants import MODE_RESTART
from pyworkflow.protocol import getProtocolFromDb
import configparser

config = configparser.ConfigParser()
config.read([os.path.join(os.path.dirname(__file__), 'config.yaml'), os.path.join(os.path.dirname(__file__), 'config_dev.yaml')])
standard_queue = os.getenv('QUEUE_STANDARD_QUEUE_NAME') or config['QUEUE'].get('STANDARD_QUEUE_NAME')
priority_queue = os.getenv('QUEUE_PRIORITY_QUEUE_NAME') or config['QUEUE'].get('PRIORITY_QUEUE_NAME')
if os.getenv('QUEUE_NODE_LIST'):
  node_list = os.getenv('QUEUE_NODE_LIST')
elif config['QUEUE'].getboolean('USE_SPECIFIC_NODES'):
  node_list = config['QUEUE'].get('NODE_LIST')
else:
  node_list = None

#TODO: add function to set whether the user wants to use slurm or not

BYTES_PER_VOXEL = 4  # EMDB maps are stored as float32
MEMORY_SAFETY_FACTOR = 3  # headroom for copies made while downloading/importing

def _detectMaxJobMemoryMB(default=131072):
  """ Largest memory (MB) a single Slurm job may request: [QUEUE] MAX_JOB_MEMORY_MB (or env
  QUEUE_MAX_JOB_MEMORY_MB) if set, otherwise 90% of the smallest node RealMemory (sinfo). """
  value = os.getenv('QUEUE_MAX_JOB_MEMORY_MB') or config['QUEUE'].get('MAX_JOB_MEMORY_MB', fallback=None)
  if value:
    return int(value)
  try:
    out = subprocess.run(['sinfo', '-h', '-N', '-o', '%m'], stdout=subprocess.PIPE,
                         stderr=subprocess.DEVNULL, timeout=30).stdout.decode().split()
    mems = [int(x) for x in out if x.isdigit()]
    if mems:
      return int(min(mems) * 0.9)
  except Exception:
    pass
  return default

# Hard cap for any memory request: what fits in one node (fixes/017-memoria-global-slurm.md).
# It used to be a fixed 128 GB, below what e.g. 3DFSC needs on 800^3 maps (~120 GB).
MAX_JOB_MEMORY_MB = _detectMaxJobMemoryMB()
MAX_IMPORT_MEMORY_MB = MAX_JOB_MEMORY_MB  # old name, still used by the compute*Memory helpers

def computeImportMemory(col, row, sec, base_memory=8192):
  """
  Estimates the Slurm memory (in MB) needed to import an EMDB map
  """
  if not (col and row and sec):
    return base_memory

  voxels = col * row * sec
  estimated_mb = (voxels * BYTES_PER_VOXEL * MEMORY_SAFETY_FACTOR) / (1024 ** 2)
  if estimated_mb <= base_memory:
    return base_memory

  memory = int(estimated_mb)
  if memory > MAX_IMPORT_MEMORY_MB:
    print("WARNING: estimated import memory (%d MB) for a %dx%dx%d map exceeds "
          "the %d MB cap, using the cap instead" % (memory, col, row, sec, MAX_IMPORT_MEMORY_MB))
    memory = MAX_IMPORT_MEMORY_MB
  return memory

# XmippProtCreateMask3D (keepBiggest) keeps ~4 double copies of the volume: measured
# ~35 B/voxel peak on EMD-4842 (480^3), so float32-based computeImportMemory falls short
# (EMD-20206, 800^3: OOM at 8 GB). See fixes/008-mask-checker-oom-keepbiggest.md
MASK_BYTES_PER_VOXEL = 40
# Xmipp Fourier-based programs (xmipp_transform_filter --fourier, xmipp_volume_correct_bfactor)
# work in double precision and keep several complex copies of the map.
FOURIER_BYTES_PER_VOXEL = 32
FOURIER_MEMORY_SAFETY_FACTOR = 1.5

def computeFourierMemory(col, row, sec, base_memory=8192):
  """
  Estimates the Slurm memory (in MB) needed by Xmipp Fourier-based programs on a col x row x sec map
  """
  if not (col and row and sec):
    return base_memory
  memory = max(base_memory, int(col * row * sec * FOURIER_BYTES_PER_VOXEL *
                                FOURIER_MEMORY_SAFETY_FACTOR / (1024 ** 2)))
  return min(memory, MAX_IMPORT_MEMORY_MB)

def computeMaskMemory(col, row, sec, base_memory=8192):
  """
  Estimates the Slurm memory (in MB) needed by XmippProtCreateMask3D on an EMDB map
  """
  if not (col and row and sec):
    return base_memory
  memory = max(base_memory, int(col * row * sec * MASK_BYTES_PER_VOXEL / (1024 ** 2)))
  return min(memory, MAX_IMPORT_MEMORY_MB)

# ucm ProtLocBFactor (scipion-em-javimaps, computations.bfactor) runs a multiprocessing Pool of
# numberOfThreads workers, each holding ~7 complex128 copies of the volume (4 ifftn per frequency).
# Measured peak (sacct MaxRSS, 10 threads): 30.1 GB on 294^3 (EMD-30652) and 13.2 GB on 216^3
# (EMD-11850), i.e. ~120-130 B/voxel per worker. With the flat 8 GB default the OOM killer kills a
# worker and Pool.map hangs until the 48 h time limit. See fixes/012-locbfactor-oom-pool-hang.md
LOCBFACTOR_BYTES_PER_VOXEL_PER_THREAD = 130
LOCBFACTOR_MEMORY_SAFETY_FACTOR = 1.3

def computeLocBfactorMemory(col, row, sec, nThreads, base_memory=8192):
  """
  Estimates the Slurm memory (in MB) needed by ucm ProtLocBFactor on the (resized) map
  """
  if not (col and row and sec):
    return base_memory
  nThreads = max(1, int(nThreads or 1))
  memory = max(base_memory, int(col * row * sec * nThreads * LOCBFACTOR_BYTES_PER_VOXEL_PER_THREAD *
                                LOCBFACTOR_MEMORY_SAFETY_FACTOR / (1024 ** 2)))
  if memory > MAX_IMPORT_MEMORY_MB:
    print("WARNING: estimated LocBFactor memory (%d MB) for a %dx%dx%d map with %d threads exceeds "
          "the %d MB cap, using the cap instead" % (memory, col, row, sec, nThreads, MAX_IMPORT_MEMORY_MB))
    memory = MAX_IMPORT_MEMORY_MB
  return memory

# MB per atom for Phenix's cryo-EM validation/fitting-check step (phenixExecution() in
# validationLevelA.py), which until now was sent to Slurm with the flat 8192 MB default
# regardless of model size. Calibrated from two direct reproductions of EMD-70833's real
# map (560^3 voxels) and model (9OTI, 43325 atoms) run standalone (outside Slurm, so
# uncapped): observed peak RSS was ~5.9 GB (~0.136 MB/atom). We round that up with margin,
# since memory usage varied noticeably between the two reproductions (raw vs
# PDBFixer-processed model) for the same entry, and we only have data points at one map
# size - this should be revisited once more entries have gone through it in production
# (see fixes/005-phenix-oom-silent-levela-skip.md).
PHENIX_MB_PER_ATOM = 0.2
PHENIX_MEMORY_SAFETY_FACTOR = 2

def computePhenixMemory(numAtoms, col=None, row=None, sec=None, base_memory=8192):
  """
  Estimates the Slurm memory (in MB) needed for Phenix's cryo-EM validation protocol.
  Memory usage is dominated by the atomic model, not by the map (a 560^3 map alone only
  needs ~2 GB per computeImportMemory), so this scales primarily with atom count; the
  map-size estimate is kept only as a floor.
  """
  memory = computeImportMemory(col, row, sec, base_memory=base_memory) if (col and row and sec) else base_memory
  if numAtoms:
    estimated_mb = int(numAtoms * PHENIX_MB_PER_ATOM * PHENIX_MEMORY_SAFETY_FACTOR)
    memory = max(memory, estimated_mb)
  if memory > MAX_IMPORT_MEMORY_MB:
    print("WARNING: estimated Phenix memory (%d MB) for %s atoms exceeds the %d MB cap, "
          "using the cap instead" % (memory, numAtoms, MAX_IMPORT_MEMORY_MB))
    memory = MAX_IMPORT_MEMORY_MB
  return memory

# spoc ProtFscFdrControl (FSC_FDRcontrol.py) was sent to Slurm with the flat 8192 MB default and
# was OOM-killed on EMD-21375 (432^3, 2026-11-18, job 464645: ReqMem 8G, OUT_OF_MEMORY). Reproduced
# standalone (uncapped, same command, hertz-tres): peak RSS 8.65 GB = ~107 B/voxel. Single data
# point at one map size, so we keep a safety margin; revisit when more entries have gone through
# it. See fixes/015-fscfdr-oom.md
FSCFDR_BYTES_PER_VOXEL = 110
FSCFDR_MEMORY_SAFETY_FACTOR = 1.3

def computeFscFdrMemory(col, row, sec, base_memory=8192):
  """
  Estimates the Slurm memory (in MB) needed by spoc ProtFscFdrControl on the half maps
  """
  if not (col and row and sec):
    return base_memory
  memory = max(base_memory, int(col * row * sec * FSCFDR_BYTES_PER_VOXEL *
                                FSCFDR_MEMORY_SAFETY_FACTOR / (1024 ** 2)))
  if memory > MAX_IMPORT_MEMORY_MB:
    print("WARNING: estimated FSC-FDR memory (%d MB) for a %dx%dx%d map exceeds "
          "the %d MB cap, using the cap instead" % (memory, col, row, sec, MAX_IMPORT_MEMORY_MB))
    memory = MAX_IMPORT_MEMORY_MB
  return memory

def waitOutput(project, prot, outputAttributeName, sleepTime=10, timeOut=432000):
  """ Wait until the output is being generated by the protocol. """

  def _loadProt():
    # Load the last version of the protocol from its own database
    loadedProt = getProtocolFromDb(prot.getProject().path,
                                   prot.getDbPath(),
                                   prot.getObjId())
    # Close DB connections
    loadedProt.getProject().closeMapper()
    loadedProt.closeMappers()
    return loadedProt

  counter = 1
  prot2 = _loadProt()

  numberOfSleeps = timeOut / sleepTime

  while (not prot2.hasAttribute(outputAttributeName)) and prot2.isActive():
    time.sleep(sleepTime)
    prot2 = _loadProt()
    if counter > numberOfSleeps:
      print("Timeout (%s) reached waiting for %s at %s" % (timeOut, outputAttributeName, prot))
      break
    counter += 1

  # Update the protocol instance to get latest changes
  project._updateProtocol(prot)

def waitOutputFile(project, prot, outputFileName, sleepTime=10, timeOut=432000):
  """ Wait until the output file is being generated by the protocol. """
  def _loadProt():
    # Load the last version of the protocol from its own database
    loadedProt = getProtocolFromDb(prot.getProject().path,
                                   prot.getDbPath(),
                                   prot.getObjId())
    # Close DB connections
    loadedProt.getProject().closeMapper()
    loadedProt.closeMappers()
    return loadedProt

  counter = 1
  prot2 = _loadProt()

  numberOfSleeps = timeOut / sleepTime
  while (not os.path.exists(os.path.join(project.getPath(), prot2._getExtraPath(outputFileName)))) and prot2.isActive():
    time.sleep(sleepTime)
    prot2 = _loadProt()
    if counter > numberOfSleeps:
      print("Timeout (%s) reached waiting for %s at %s" % (timeOut, outputFileName, prot))
      break
    counter += 1

# =====================================================================================
# Centralised Slurm memory management (fixes/016-oom-retry-resolution3d.md,
# fixes/017-memoria-global-slurm.md)
#
# 1. sendToSlurm() estimates the memory of EVERY protocol from its class and the size of its
#    largest input volume (MEMORY_PROFILES, bytes per voxel). Unknown classes get
#    DEFAULT_BYTES_PER_VOXEL instead of a flat 8 GB. An explicit `memory` from the caller is kept
#    as a floor (e.g. Phenix, which scales with the number of atoms).
# 2. Every finished Slurm attempt (protocols and our own scripts) is stored in MySQL table
#    vrs.job_memory (class, dims, requested, MaxRSS, state...) to recalibrate the profiles.
# 3. If Slurm kills a job for OOM it is relaunched with OOM_RETRY_MEMORY_FACTOR x memory until
#    MAX_JOB_MEMORY_MB (what fits in one node).
# 4. If it still runs out of memory at that cap, the report explains it (validationReport.write).
# =====================================================================================

BASE_MEMORY_MB = 8192
# Measured peak RSS in bytes per voxel of the largest input volume (no margin added here).
# 'perThread': the value is per worker thread (multiplied by numberOfThreads).
MEMORY_PROFILES = {
  'ProtImportVolumes':      {'bpv': 12},    # float32 map + copies (old computeImportMemory)
  'XmippProtCreateMask3D':  {'bpv': 35},    # EMD-4842 480^3 (fix 008)
  'XmippProtResolution3D':  {'bpv': 24},    # EMD-49921 800^3: 12.0 GB (fix 016)
  'ProtFscFdrControl':      {'bpv': 107},   # EMD-21375 432^3: 8.65 GB (fix 015)
  'Prot3DFSC':              {'bpv': 255},   # EMD-49921 crops 256^3: 4.3 GB, 400^3: 15.3 GB (fix 017)
  'ProtLocBFactor':         {'bpv': 130, 'perThread': True},  # EMD-30652/11850 (fix 012)
}
DEFAULT_BYTES_PER_VOXEL = 48  # unknown protocols: xmipp Fourier programs in double precision
MEMORY_SAFETY_MARGIN = 1.3

OOM_MAX_RETRIES = 5          # x2 each time, but never above MAX_JOB_MEMORY_MB
OOM_RETRY_MEMORY_FACTOR = 2

# Set by waitUntilFinishes/submitSlurmScriptAndWait when the last waited job ran out of memory
# even at MAX_JOB_MEMORY_MB; consumed by validationReport.write() to explain the failure.
LAST_MEMORY_FAILURE = None

def _mrcHeaderDims(fn):
  """ (nx, ny, nz) from an MRC/CCP4 header (plain or .gz), or None. """
  try:
    opener = gzip.open if fn.endswith('.gz') else open
    with opener(fn, 'rb') as f:
      header = f.read(12)
    dims = struct.unpack('<3i', header)
    if all(0 < d < 100000 for d in dims):
      return tuple(int(d) for d in dims)
  except Exception:
    pass
  return None

def getProtocolInputDims(prot):
  """ Dimensions (x, y, z) of the largest input volume of a protocol (pointers such as
  inputVolume, half maps, masks, SetOfVolumes...). For imports, read the header of the file
  pattern. Returns None if no volume input is found. """
  best, bestVoxels = None, 0
  try:
    for _, pointer in prot.iterInputAttributes():
      try:
        obj = pointer.get()
        dims = obj.getDim() if obj is not None and hasattr(obj, 'getDim') else None
        if dims and len(dims) >= 3 and all(dims[:3]):
          voxels = int(dims[0]) * int(dims[1]) * int(dims[2])
          if voxels > bestVoxels:
            best, bestVoxels = tuple(int(d) for d in dims[:3]), voxels
      except Exception:
        continue
  except Exception:
    pass
  if best is None:
    try:
      pattern = prot.filesPattern.get() if hasattr(prot, 'filesPattern') else None
      folder = prot.filesPath.get() if hasattr(prot, 'filesPath') else None
      maskPath = prot.maskPath.get() if hasattr(prot, 'maskPath') else None  # ProtImportMask
      candidates = glob.glob(pattern) if pattern else []
      if not candidates and pattern and folder:
        candidates = glob.glob(os.path.join(folder, pattern))
      if not candidates and folder and os.path.isfile(folder):  # map given directly as filesPath
        candidates = [folder]
      if not candidates and maskPath and os.path.isfile(maskPath):
        candidates = [maskPath]
      for fn in candidates[:1]:
        best = _mrcHeaderDims(fn)
    except Exception:
      pass
  return best

# ---------- Phase 3: profiles learned from vrs.job_memory (fixes/017) ----------
# Only rows where memory is dominated by the data are used (MaxRSS >= LEARN_MIN_RSS_MB, so the fixed
# overhead of Python/Scipion does not inflate B/voxel on small maps).
#  - >= LEARN_MIN_SAMPLES successful runs: bpv = p95 of observed B/voxel (may go below the table).
#  - fewer: bpv = max(table, max observed).
#  - OOM attempts whose protocol never finished afterwards: the need was above what was requested,
#    so bpv >= requested_bpv * OOM_RETRY_MEMORY_FACTOR / MEMORY_SAFETY_MARGIN.
LEARN_MEMORY_PROFILES = (os.getenv('QUEUE_LEARN_MEMORY_PROFILES') or
                         config['QUEUE'].get('LEARN_MEMORY_PROFILES', fallback='True')).lower() in ('1', 'true', 'yes')
LEARN_MIN_RSS_MB = 4096
LEARN_MIN_SAMPLES = 5
LEARN_WINDOW_DAYS = 180
LEARN_CACHE_SECONDS = 3600
_learnedCache = {'time': 0, 'profiles': {}}

def _percentile(values, q):
  values = sorted(values)
  if not values:
    return None
  k = (len(values) - 1) * q
  lo, hi = int(k), min(int(k) + 1, len(values) - 1)
  return values[lo] + (values[hi] - values[lo]) * (k - lo)

def computeLearnedProfiles(rows=None):
  """ {prot_class: {'bpv': learned B/voxel, 'n_ok': int, 'n_oom': int, 'source': str}} from job_memory.
  `rows` (for tests): iterable of dicts with the job_memory columns. """
  if rows is None:
    connection = _dbConnect()
    cursor = connection.cursor(dictionary=True)
    _ensureJobMemoryTable(cursor)
    cursor.execute("""SELECT project, prot_id, prot_class, state, prot_status, voxels, n_threads,
                             req_mb, max_rss_mb
                      FROM job_memory
                      WHERE voxels IS NOT NULL AND voxels > 0 AND recorded >= %s""",
                   (int(time.time()) - LEARN_WINDOW_DAYS * 86400,))
    rows = cursor.fetchall()
    cursor.close()
    connection.close()
  perClass = {}
  finishedKeys = set()
  for r in rows:
    if r.get('prot_status') == 'finished':
      finishedKeys.add((r.get('project'), r.get('prot_id'), r.get('prot_class')))
  for r in rows:
    cls = r['prot_class']
    profile = MEMORY_PROFILES.get(cls, {})
    threads = max(1, int(r.get('n_threads') or 1)) if profile.get('perThread') else 1
    voxels = float(r['voxels'])
    d = perClass.setdefault(cls, {'ok': [], 'oom': []})
    state = (r.get('state') or '')
    # protocol finished OK (Slurm may still say FAILED if the batch script exits != 0 afterwards)
    if r.get('prot_status') == 'finished' and not state.startswith(('OUT_OF_ME', 'CANCELLED')) and \
            r.get('max_rss_mb') and r['max_rss_mb'] >= LEARN_MIN_RSS_MB:
      d['ok'].append(r['max_rss_mb'] * 1048576.0 / voxels / threads)
    elif state.startswith('OUT_OF_ME') and (r.get('req_mb') or 0) > BASE_MEMORY_MB and \
            (r.get('project'), r.get('prot_id'), cls) not in finishedKeys:
      d['oom'].append(r['req_mb'] * 1048576.0 / voxels / threads)
  learned = {}
  for cls, d in perClass.items():
    table = MEMORY_PROFILES.get(cls, {'bpv': DEFAULT_BYTES_PER_VOXEL})['bpv']
    bpv, source = None, None
    if len(d['ok']) >= LEARN_MIN_SAMPLES:
      bpv, source = _percentile(d['ok'], 0.95), 'p95'
    elif d['ok']:
      bpv, source = max(table, max(d['ok'])), 'max(table,observed)'
    if d['oom']:
      oomBpv = max(d['oom']) * OOM_RETRY_MEMORY_FACTOR / MEMORY_SAFETY_MARGIN
      if bpv is None or oomBpv > bpv:
        bpv, source = max(table, oomBpv), 'oom'
    if bpv is not None:
      learned[cls] = {'bpv': round(bpv, 1), 'n_ok': len(d['ok']), 'n_oom': len(d['oom']), 'source': source}
  return learned

def getLearnedProfiles():
  if not LEARN_MEMORY_PROFILES:
    return {}
  if time.time() - _learnedCache['time'] > LEARN_CACHE_SECONDS:
    try:
      _learnedCache['profiles'] = computeLearnedProfiles()
    except Exception as e:
      print("job_memory: could not learn memory profiles: %s" % e, flush=True)
    _learnedCache['time'] = time.time()
  return _learnedCache['profiles']

def getBytesPerVoxel(className):
  """ (bpv, perThread, source) for a protocol class: learned profile if any, else table/default. """
  profile = MEMORY_PROFILES.get(className, {'bpv': DEFAULT_BYTES_PER_VOXEL})
  learned = getLearnedProfiles().get(className)
  if learned:
    return learned['bpv'], profile.get('perThread', False), 'learned:' + learned['source']
  return profile['bpv'], profile.get('perThread', False), 'table' if className in MEMORY_PROFILES else 'default'

def estimateProtocolMemory(prot, dims=None, nThreads=None):
  """ Estimated Slurm memory (MB) for a protocol. Returns (memoryMB, dims, bytesPerVoxel). """
  dims = dims or getProtocolInputDims(prot)
  bpv, perThread, source = getBytesPerVoxel(prot.getClassName())
  profile = {'perThread': perThread}
  if profile.get('perThread'):
    bpv *= max(1, int(nThreads or 1))
  if not dims:
    return BASE_MEMORY_MB, None, bpv
  voxels = dims[0] * dims[1] * dims[2]
  memory = max(BASE_MEMORY_MB, int(voxels * bpv * MEMORY_SAFETY_MARGIN / (1024 ** 2)))
  return memory, dims, bpv

def sendToSlurm(prot, memory=None, hours=48, GPU=False, nGPUs=1, nMPIs=None, nThreads=None, priority=False):
    threads = nThreads if nThreads else int(prot.numberOfThreads)
    estimated, dims, bpv = estimateProtocolMemory(prot, nThreads=threads)
    requested = max(estimated, int(memory or 0))
    if requested > MAX_JOB_MEMORY_MB:
      print("WARNING MEMORY: %s needs ~%d MB (dims %s) but the per-job cap is %d MB; trying with the cap"
            % (prot.getClassName(), requested, dims, MAX_JOB_MEMORY_MB), flush=True)
      requested = MAX_JOB_MEMORY_MB
    print("MEMORY: %s '%s' dims=%s -> %d MB (estimate %d MB @ %s B/voxel [%s], caller %s)"
          % (prot.getClassName(), prot.getObjLabel(), dims, requested, estimated, bpv,
             getBytesPerVoxel(prot.getClassName())[2], memory), flush=True)
    prot._useQueue.set(Boolean(True))
    QUEUE_PARAMS = (priority_queue if priority else standard_queue,
                    {'JOB_MEMORY': requested, 'JOB_TIME': hours, 'GPU_COUNT': nGPUs if GPU else 0,
                     'JOB_NODES': nMPIs if nMPIs else int(prot.numberOfMpi), 'JOB_THREADS': threads,
                     # Slurm job name = protocol class, so squeue/sacct are readable
                     'JOB_NAME': prot.getClassName(),
                     # bookkeeping for vrs.job_memory (ignored by the submit template)
                     'VRS_ESTIMATED_MEMORY': estimated,
                     'VRS_DIMS': list(dims) if dims else None})
    prot._queueParams.set(json.dumps(QUEUE_PARAMS))

# ---------- vrs.job_memory ----------

def _dbConnect():
  import mysql.connector
  return mysql.connector.connect(host='localhost', user='vrs', password='', database='vrs',
                                 connection_timeout=10)

_JOB_MEMORY_TABLE_READY = False

def _ensureJobMemoryTable(cursor):
  global _JOB_MEMORY_TABLE_READY
  if _JOB_MEMORY_TABLE_READY:
    return
  cursor.execute("""CREATE TABLE IF NOT EXISTS job_memory (
                      id INT AUTO_INCREMENT PRIMARY KEY,
                      recorded INT NOT NULL,
                      project VARCHAR(255),
                      prot_id INT,
                      prot_class VARCHAR(128),
                      prot_label VARCHAR(255),
                      job_id VARCHAR(32),
                      node VARCHAR(64),
                      state VARCHAR(32),
                      elapsed_s INT,
                      dim_x INT, dim_y INT, dim_z INT,
                      voxels BIGINT,
                      n_threads INT, n_mpi INT, n_gpus INT,
                      estimated_mb INT,
                      req_mb INT,
                      max_rss_mb INT,
                      attempt INT,
                      prot_status VARCHAR(32),
                      INDEX idx_class (prot_class),
                      INDEX idx_job (job_id))""")
  cursor.execute("SHOW COLUMNS FROM job_memory LIKE 'prot_status'")
  if not cursor.fetchall():
    cursor.execute("ALTER TABLE job_memory ADD COLUMN prot_status VARCHAR(32)")
  _JOB_MEMORY_TABLE_READY = True

def _parseSlurmMemMB(value):
  """ '16788748K' / '23437M' / '8G' / '' -> MB (int) or None """
  value = (value or '').strip()
  if not value:
    return None
  units = {'K': 1.0 / 1024, 'M': 1, 'G': 1024, 'T': 1024 * 1024}
  try:
    if value[-1].upper() in units:
      return int(float(value[:-1]) * units[value[-1].upper()])
    return int(float(value) / (1024 ** 2))
  except ValueError:
    return None

def _sacctJobInfo(jobId, waitSeconds=90):
  """ Final accounting of a job: dict(state, req_mb, max_rss_mb, elapsed_s, node) or None.
  Waits a little because the batch step (MaxRSS) is written after the job leaves the queue. """
  deadline = time.time() + waitSeconds
  while True:
    try:
      out = subprocess.run(['sacct', '-j', str(jobId), '-n', '-P', '-o',
                            'JobID,State,ReqMem,MaxRSS,ElapsedRaw,NodeList'],
                           stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, timeout=60).stdout.decode()
    except Exception:
      return None
    info, maxRss, stepsDone, hasBatch = None, None, True, False
    for line in out.strip().splitlines():
      fields = line.split('|')
      if len(fields) < 6:
        continue
      jid, state, reqMem, rss, elapsed, node = fields[:6]
      if jid == str(jobId):
        info = {'state': state.split()[0] if state else state, 'req_mb': _parseSlurmMemMB(reqMem),
                'elapsed_s': int(elapsed) if elapsed.isdigit() else None, 'node': node}
      else:
        hasBatch = hasBatch or jid.endswith('.batch')
        if state.startswith(('RUNNING', 'PENDING', 'COMPLETING')):
          stepsDone = False
        mb = _parseSlurmMemMB(rss)
        if mb is not None:
          maxRss = max(maxRss or 0, mb)
    if info and stepsDone and (hasBatch or info['state'].startswith('PENDING')) and \
            not info['state'].startswith(('RUNNING', 'PENDING', 'COMPLETING')):
      info['max_rss_mb'] = maxRss
      return info
    if time.time() > deadline:
      if info:
        info['max_rss_mb'] = maxRss
      return info
    time.sleep(5)

def recordJobMemory(jobId, protClass, project=None, protId=None, label=None, dims=None, nThreads=None,
                    nMpi=None, nGpus=None, estimatedMB=None, attempt=0, protStatus=None):
  """ Store the accounting of a finished Slurm job in vrs.job_memory. Never raises. """
  try:
    if not jobId:
      return None
    info = _sacctJobInfo(jobId)
    if not info:
      return None
    dims = list(dims) if dims else [None, None, None]
    voxels = dims[0] * dims[1] * dims[2] if all(dims) else None
    connection = _dbConnect()
    cursor = connection.cursor()
    _ensureJobMemoryTable(cursor)
    cursor.execute("""INSERT INTO job_memory (recorded, project, prot_id, prot_class, prot_label, job_id,
                        node, state, elapsed_s, dim_x, dim_y, dim_z, voxels, n_threads, n_mpi, n_gpus,
                        estimated_mb, req_mb, max_rss_mb, attempt, prot_status)
                      VALUES (%s,%s,%s,%s,%s,%s,%s,%s,%s,%s,%s,%s,%s,%s,%s,%s,%s,%s,%s,%s,%s)""",
                   (int(time.time()), project, protId, protClass, (label or '')[:255], str(jobId),
                    info.get('node'), info.get('state'), info.get('elapsed_s'), dims[0], dims[1], dims[2],
                    voxels, nThreads, nMpi, nGpus, estimatedMB, info.get('req_mb'), info.get('max_rss_mb'),
                    attempt, protStatus))
    connection.commit()
    cursor.close()
    connection.close()
    return info
  except Exception as e:
    print("job_memory: could not record job %s (%s): %s" % (jobId, protClass, e), flush=True)
    return None

# ---------- OOM detection / relaunch ----------

def _findProtocolJobIds(project, prot, since, exclude=()):
  """ Slurm job id (as a 1-element list) of the current attempt of a protocol: submitted/running
  after `since` (epoch), matched by job name (class or numeric id) and working directory (the
  project), excluding job ids of previous attempts. """
  exclude = set(str(e) for e in exclude)
  jobIds = []
  try:
    jobIds = [str(j) for j in (prot.getJobIds() or []) if str(j).strip()]
  except Exception:
    pass
  jobIds = [j for j in jobIds if j not in exclude]
  if jobIds:
    return jobIds[-1:]
  try:
    names = '%s,%s' % (prot.getClassName(), prot.strId())
    start = time.strftime('%Y-%m-%dT%H:%M:%S', time.localtime(since))
    out = subprocess.run(['sacct', '-X', '-n', '-P', '--name=' + names, '-S', start,
                          '-o', 'JobID,WorkDir'], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL,
                         timeout=60).stdout.decode()
    projectDir = os.path.realpath(project.getPath())
    for line in out.strip().splitlines():
      jid, workDir = (line.split('|') + [''])[:2]
      if workDir and os.path.realpath(workDir) == projectDir and jid not in exclude:
        jobIds.append(jid)
  except Exception:
    pass
  return sorted(jobIds, key=lambda j: int(j) if j.isdigit() else 0)[-1:]

def _protocolWasOOMKilled(project, prot, jobIds=()):
  logsDir = os.path.join(project.getPath(), prot.getWorkingDir(), 'logs')
  for fn in glob.glob(os.path.join(logsDir, '*.job.err')):
    try:
      with open(fn, errors='ignore') as f:
        if 'oom_kill' in f.read():
          return True
    except OSError:
      pass
  for jobId in jobIds:
    try:
      out = subprocess.run(['sacct', '-j', str(jobId), '-n', '-P', '-o', 'State'],
                           stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, timeout=60).stdout.decode()
      if 'OUT_OF_MEMORY' in out:
        return True
    except Exception:
      pass
  return False

def _relaunchWithMoreMemory(project, prot):
  """ Relaunch a failed (OOM-killed) Slurm protocol with more memory. Returns True if relaunched. """
  try:
    if not prot._useQueue.get():
      return False
    queueName, params = json.loads(prot._queueParams.get())
    oldMemory = int(params.get('JOB_MEMORY', BASE_MEMORY_MB))
    newMemory = min(int(oldMemory * OOM_RETRY_MEMORY_FACTOR), MAX_JOB_MEMORY_MB)
    if newMemory <= oldMemory:
      print("OOM: %s already at the %d MB cap, not relaunching" % (prot.getRunName(), oldMemory), flush=True)
      return False
    params['JOB_MEMORY'] = newMemory
    prot._queueParams.set(json.dumps((queueName, params)))
    prot.runMode.set(MODE_RESTART)
    print("OOM: %s was killed by Slurm with %d MB, relaunching with %d MB"
          % (prot.getRunName(), oldMemory, newMemory), flush=True)
    project.launchProtocol(prot)
    return True
  except Exception as e:
    print("OOM: could not relaunch %s: %s" % (prot, e), flush=True)
    return False

# ---------- Phase 2: protocols whose Slurm job died or hung (fixes/017) ----------
# (a) The Slurm job ended but the protocol is still "running" in its run.db (e.g. the main Python
#     process was OOM-killed, or the node rebooted): after JOB_DEAD_GRACE seconds the protocol is
#     marked failed, so the OOM relaunch (or the normal failure path) can act.
# (b) The job is still running but the kernel OOM-killed a process inside it (e.g. a multiprocessing
#     Pool worker: Pool.map then waits forever until the 48 h limit, fix 012). Read the job cgroup
#     oom_kill counter (srun --overlap, works on any node). If it stays > 0 and the protocol is still
#     running after JOB_HUNG_OOM_GRACE seconds, cancel the job and treat it as an OOM failure.
JOB_HEALTH_CHECK_SECONDS = 300
JOB_DEAD_GRACE = 120
JOB_HUNG_OOM_GRACE = 600
_ACTIVE_SLURM_STATES = ('PENDING', 'RUNNING', 'REQUEUED', 'SUSPENDED', 'COMPLETING', 'CONFIGURING',
                        'RESIZING', 'SIGNALING', 'STAGE_OUT', 'REQUEUE_HOLD', 'REQUEUE_FED')

def _slurmJobState(jobId):
  """ Main state of a Slurm job (e.g. 'RUNNING', 'COMPLETED', 'OUT_OF_MEMORY') or None if unknown. """
  try:
    out = subprocess.run(['sacct', '-j', str(jobId), '-X', '-n', '-P', '-o', 'State'],
                         stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, timeout=60)
    if out.returncode != 0:
      return None
    lines = out.stdout.decode().split()
    return lines[0].strip() if lines else None
  except Exception:
    return None

def _slurmJobNearMemoryLimit(jobId, fraction=0.7):
  """ True if the running job's MaxRSS (sstat, no extra job step) is >= fraction of its requested
  memory, or if it cannot be determined. Avoids an srun step every health check (fix 019). """
  try:
    req = _parseSlurmMemMB(subprocess.run(['sacct', '-j', str(jobId), '-X', '-n', '-P', '-o', 'ReqMem'],
                                          stdout=subprocess.PIPE, stderr=subprocess.DEVNULL,
                                          timeout=60).stdout.decode().strip())
    out = subprocess.run(['sstat', '-j', '%s.batch' % jobId, '-n', '-P', '-o', 'MaxRSS'],
                         stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, timeout=60)
    rss = _parseSlurmMemMB(out.stdout.decode().strip().split('\n')[0]) if out.returncode == 0 else None
    if not req or rss is None:
      return True
    return rss >= fraction * req
  except Exception:
    return True

def _slurmJobOomKills(jobId):
  """ Number of oom_kill events in a RUNNING job's cgroups (job + all its steps), read from inside
  the allocation with srun --overlap. Works with cgroup v2 (memory.events, e.g. hertz-tres) and
  cgroup v1 (memory.oom_control per step, e.g. mayr). Returns an int, or None if it cannot be read. """
  script = r"""t=0
for f in $(find /sys/fs/cgroup/system.slice/slurmstepd.scope/job_$SLURM_JOB_ID \
                /sys/fs/cgroup/memory/slurm/uid_$(id -u)/job_$SLURM_JOB_ID \
                \( -name memory.events -o -name memory.oom_control \) 2>/dev/null); do
  v=$(awk '$1=="oom_kill"{print $2}' $f); t=$((t+${v:-0}))
done
echo $t"""
  try:
    out = subprocess.run(['srun', '--jobid=%s' % jobId, '--overlap', '-n1', '-N1', 'bash', '-c', script],
                         stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, timeout=120)
    value = out.stdout.decode().strip().split()
    return int(value[-1]) if out.returncode == 0 and value and value[-1].isdigit() else None
  except Exception:
    return None

def _markProtocolFailed(prot, msg):
  """ Persist a failed status in the protocol's own run.db (what waitUntilFinishes polls). """
  try:
    dbProt = getProtocolFromDb(prot.getProject().path, prot.getDbPath(), prot.getObjId())
    dbProt.setFailed(msg)
    dbProt._store()
    dbProt.getProject().closeMapper()
    dbProt.closeMappers()
    return True
  except Exception as e:
    print("HEALTH: could not mark %s as failed: %s" % (prot, e), flush=True)
    return False

class _JobHealth:
  """ Periodic health check of the Slurm job behind a protocol attempt. """
  def __init__(self, project, prot, since, exclude=()):
    self.project, self.prot, self.since, self.exclude = project, prot, since, exclude
    self.jobIds, self.lastCheck = [], time.time()
    self.goneSince, self.oomSince = None, None
    self.forcedOOM = False

  def check(self, prot2):
    """ Returns True if the protocol was declared dead (marked failed in run.db). """
    now = time.time()
    if now - self.lastCheck < JOB_HEALTH_CHECK_SECONDS:
      return False
    self.lastCheck = now
    if not self.jobIds:
      self.jobIds = _findProtocolJobIds(self.project, prot2, self.since, self.exclude)
      if not self.jobIds:
        return False
    jobId = self.jobIds[-1]
    state = _slurmJobState(jobId)
    if state is None:
      return False
    if not state.startswith(_ACTIVE_SLURM_STATES):
      # (a) job gone, protocol still active
      self.goneSince = self.goneSince or now
      if now - self.goneSince >= JOB_DEAD_GRACE:
        oom = state.startswith('OUT_OF_ME') or _protocolWasOOMKilled(self.project, prot2, [jobId])
        self.forcedOOM = self.forcedOOM or oom
        msg = ("Slurm job %s ended (%s) but the protocol was still marked as running: its main process "
               "probably died%s." % (jobId, state, " (out of memory)" if oom else ""))
        print("HEALTH: %s: %s" % (self.prot.getRunName(), msg), flush=True)
        return _markProtocolFailed(self.prot, msg)
      return False
    self.goneSince = None
    if state.startswith('RUNNING'):
      # (b) process OOM-killed inside a running job (only look when memory use is close to the limit)
      kills = _slurmJobOomKills(jobId) if (self.oomSince or _slurmJobNearMemoryLimit(jobId)) else 0
      if kills:
        self.oomSince = self.oomSince or now
        if now - self.oomSince >= JOB_HUNG_OOM_GRACE:
          msg = ("Slurm job %s: a process was killed for running out of memory (%d oom_kill events) and "
                 "the protocol did not finish in %d s; cancelling it." % (jobId, kills, JOB_HUNG_OOM_GRACE))
          print("HEALTH: %s: %s" % (self.prot.getRunName(), msg), flush=True)
          subprocess.run(['scancel', str(jobId)], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
          self.forcedOOM = True
          return _markProtocolFailed(self.prot, msg)
    return False

def _memoryFailureInfo(className, label, requestedMB, dims):
  return {'class': className, 'label': label, 'requested_mb': requestedMB, 'dims': dims,
          'cap_mb': MAX_JOB_MEMORY_MB}

def waitUntilFinishes(project, prot, sleepTime=10, timeOut=432000, oomRetries=OOM_MAX_RETRIES):
  """ Wait until the protocol finishes. Each Slurm attempt is recorded in vrs.job_memory. If it
  fails because Slurm killed it for running out of memory, relaunch it with more memory
  (x2, up to MAX_JOB_MEMORY_MB). """
  global LAST_MEMORY_FAILURE
  LAST_MEMORY_FAILURE = None

  def _loadProt():
    # Load the last version of the protocol from its own database
    loadedProt = getProtocolFromDb(prot.getProject().path,
                                   prot.getDbPath(),
                                   prot.getObjId())
    # Close DB connections
    loadedProt.getProject().closeMapper()
    loadedProt.closeMappers()
    return loadedProt

  retries = 0
  attemptStart = time.time()
  seenJobIds = set()
  useQueue = bool(prot._useQueue.get()) if prot._useQueue.hasValue() else False
  while True:
    counter = 1
    prot2 = _loadProt()
    health = _JobHealth(project, prot, attemptStart, seenJobIds) if useQueue else None

    numberOfSleeps = timeOut / sleepTime

    while not prot2.isFinished() and not prot2.isFailed() and not prot2.isAborted():
      time.sleep(sleepTime)
      prot2 = _loadProt()
      if health is not None and prot2.isActive() and health.check(prot2):
        prot2 = _loadProt()
      if counter > numberOfSleeps:
        print("Timeout (%s) reached waiting for %s to finish" % (timeOut, prot))
        break
      counter += 1

    # Update the protocol instance to get latest changes
    project._updateProtocol(prot)

    if not useQueue:
      break

    queueName, params = prot.getQueueParams()
    jobIds = (health.jobIds if health is not None and health.jobIds else []) or \
             _findProtocolJobIds(project, prot2, attemptStart, seenJobIds)
    seenJobIds.update(jobIds)
    for jobId in jobIds:
      recordJobMemory(jobId, prot.getClassName(), project=project.getShortName(), protId=prot.getObjId(),
                      label=prot.getObjLabel(), dims=params.get('VRS_DIMS'),
                      nThreads=params.get('JOB_THREADS'), nMpi=params.get('JOB_NODES'),
                      nGpus=params.get('GPU_COUNT'), estimatedMB=params.get('VRS_ESTIMATED_MEMORY'),
                      attempt=retries, protStatus=prot2.getStatus())

    oomFailure = prot2.isFailed() and ((health is not None and health.forcedOOM) or
                                       _protocolWasOOMKilled(project, prot2, jobIds))
    if not oomFailure:
      break
    requested = int(params.get('JOB_MEMORY', BASE_MEMORY_MB))
    if retries >= oomRetries or requested >= MAX_JOB_MEMORY_MB:
      LAST_MEMORY_FAILURE = _memoryFailureInfo(prot.getClassName(), prot.getObjLabel(), requested,
                                               params.get('VRS_DIMS'))
      print("OOM: %s ran out of memory with %d MB (cap %d MB), giving up"
            % (prot.getRunName(), requested, MAX_JOB_MEMORY_MB), flush=True)
      break
    attemptStart = time.time()
    if not _relaunchWithMoreMemory(project, prot):
      break
    retries += 1

def _setLastJobMemoryStatus(jobId, status):
  try:
    connection = _dbConnect()
    cursor = connection.cursor()
    cursor.execute("UPDATE job_memory SET prot_status=%s WHERE job_id=%s", (status, str(jobId)))
    connection.commit()
    cursor.close()
    connection.close()
  except Exception:
    pass

def _slurmJobIdFromSbatch(output):
  for token in reversed((output or '').split()):
    if token.isdigit():
      return token
  return None

def submitSlurmScriptAndWait(jobname, path, command, nTasks=1, cpusPerTask=1, memory=BASE_MEMORY_MB, nGPUs=0,
                             hours=48, priority=False, sleepTime=30, oomRetries=OOM_MAX_RETRIES, dims=None):
  """ createScriptForSlurm + sbatch + wait for the job to leave the queue. Each attempt is recorded
  in vrs.job_memory (class = jobname without the trailing random number). If Slurm kills it for
  running out of memory, resubmit it with more memory (x2, up to MAX_JOB_MEMORY_MB).
  Returns the path of the Slurm script (its .job.out/.job.err live next to it). """
  global LAST_MEMORY_FAILURE
  LAST_MEMORY_FAILURE = None
  className = jobname.rstrip('0123456789').rstrip('_') or jobname
  if dims and all(dims):
    learned = getLearnedProfiles().get(className)
    if learned:
      learnedMB = int(dims[0] * dims[1] * dims[2] * learned['bpv'] * MEMORY_SAFETY_MARGIN / (1024 ** 2))
      if learnedMB > memory:
        print("MEMORY: %s dims=%s -> %d MB (learned %s B/voxel, caller %d MB)"
              % (className, tuple(dims), learnedMB, learned['bpv'], memory), flush=True)
        memory = learnedMB
  memory = min(int(memory), MAX_JOB_MEMORY_MB)
  for attempt in range(oomRetries + 1):
    slurmScriptPath = createScriptForSlurm(jobname, path, command, nTasks=nTasks, cpusPerTask=cpusPerTask,
                                           memory=memory, nGPUs=nGPUs, hours=hours, priority=priority)
    fnErr = os.path.join(path, jobname + '.job.err')
    errOffset = os.path.getsize(fnErr) if os.path.exists(fnErr) else 0  # .job.err is opened in append mode
    out = subprocess.run('sbatch %s' % slurmScriptPath, shell=True, stdout=subprocess.PIPE).stdout.decode()
    print(out.strip(), flush=True)
    jobId = _slurmJobIdFromSbatch(out)
    time.sleep(sleepTime)
    lastCheck, oomSince, forcedOOM = time.time(), None, False
    while not checkIfJobFinished(jobname):
      time.sleep(sleepTime)
      # Phase 2 (b): a process inside the job was OOM-killed but the job keeps running
      if jobId and time.time() - lastCheck >= JOB_HEALTH_CHECK_SECONDS:
        lastCheck = time.time()
        if (_slurmJobState(jobId) or '').startswith('RUNNING') and (oomSince or _slurmJobNearMemoryLimit(jobId)) \
                and _slurmJobOomKills(jobId):
          oomSince = oomSince or time.time()
          if time.time() - oomSince >= JOB_HUNG_OOM_GRACE:
            print("HEALTH: Slurm job %s (%s) had an oom_kill and is still running after %d s; cancelling it"
                  % (jobId, jobname, JOB_HUNG_OOM_GRACE), flush=True)
            subprocess.run(['scancel', str(jobId)], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
            forcedOOM = True
    info = recordJobMemory(jobId, className, project=os.path.basename(os.path.dirname(os.path.normpath(path))),
                           label=jobname, dims=dims, nThreads=cpusPerTask, nMpi=nTasks, nGpus=nGPUs,
                           estimatedMB=memory if attempt == 0 else None, attempt=attempt,
                           protStatus=None)
    oomKilled = forcedOOM
    if os.path.exists(fnErr):
      with open(fnErr, errors='ignore') as f:
        f.seek(errOffset)
        oomKilled = oomKilled or 'oom_kill' in f.read()
    if not oomKilled:
      if info and info.get('state') == 'COMPLETED':
        _setLastJobMemoryStatus(jobId, 'finished')
      break
    newMemory = min(int(memory * OOM_RETRY_MEMORY_FACTOR), MAX_JOB_MEMORY_MB)
    if attempt == oomRetries or newMemory <= memory:
      LAST_MEMORY_FAILURE = _memoryFailureInfo(className, jobname, memory, dims)
      print("OOM: Slurm job %s killed with %d MB (cap %d MB), giving up" % (jobname, memory, MAX_JOB_MEMORY_MB),
            flush=True)
      break
    print("OOM: Slurm job %s killed with %d MB, resubmitting with %d MB" % (jobname, memory, newMemory), flush=True)
    memory = newMemory
  return slurmScriptPath

def memoryFailureMessage():
  """ LaTeX explanation for the report if the last waited job ran out of memory at the cap, else ''.
  Consumes the flag. """
  global LAST_MEMORY_FAILURE
  info, LAST_MEMORY_FAILURE = LAST_MEMORY_FAILURE, None
  if not info:
    return ''
  dims = info.get('dims')
  size = ' (map size %s)' % 'x'.join(str(d) for d in dims) if dims else ''
  return ("{\\color{red} \\textbf{REASON: the analysis ran out of memory%s even with %d GB, the maximum "
          "available for a single job in the validation server. The map is too large for this "
          "method.}}\\\\ \n" % (size, int(round(info['requested_mb'] / 1024.0))))

#TODO: allow the user to add parameters (e.g. prot.gpuList.set(7))

def skipSlurm(prot, GPUId):
    prot._useQueue.set(Boolean(False))
    prot.gpuList.set(GPUId)

def createScriptForSlurm(jobname, path, command, nTasks=1, cpusPerTask=1, memory=8192, nGPUs=0, hours=48, priority=False):
  script = """#!/bin/bash
#SBATCH --export=ALL
#SBATCH -J %s
#SBATCH -o %s
#SBATCH -e %s
#SBATCH --open-mode=append
%s
#SBATCH -p %s
#SBATCH --time=%d:00:00 --ntasks=%d --cpus-per-task=%d --mem=%d --gres=gpu:%d
  
%s""" % (jobname,
         os.path.join(path, jobname + '.job.out'),
         os.path.join(path, jobname + '.job.err'),
         f'#SBATCH --nodelist={node_list}' if node_list else '',
         priority_queue if priority else standard_queue,
         hours, nTasks, cpusPerTask, memory, nGPUs, command)
  with open(os.path.join(path, jobname + '.sh'), 'w') as archivo:
    archivo.write(script)
  return os.path.join(path, jobname + '.sh')

def checkIfJobFinished(jobname):
  command = 'squeue -o "%.500j"'
  process = subprocess.Popen(command.split(), stdout=subprocess.PIPE)
  output, _ = process.communicate()
  output = output.decode('utf-8')

  return jobname not in output