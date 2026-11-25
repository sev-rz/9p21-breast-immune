"""Download the breast RNA and copy-number tables (cBioPortal DataHub) and the MSigDB C1 band gene sets.

Usage:  python scripts/download_expression.py
Writes data/raw/brca_rna_rsem.txt, data/raw/brca_cna_gistic.txt and data/raw/c1.all.v2024.1.Hs.symbols.gmt,
and checks them against metadata/checksums.sha256. Files already present with the right checksum are skipped.
The DataHub archive (509 MB) holds the whole study; only two tables are kept and the archive is deleted.
"""
import hashlib, os, subprocess, sys, tarfile

STUDY = 'brca_tcga_pan_can_atlas_2018'
TAR_URL = f'https://datahub.assets.cbioportal.org/{STUDY}.tar.gz'
GMT_URL = 'https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2024.1.Hs/c1.all.v2024.1.Hs.symbols.gmt'
FILES = {  # destination -> member of the archive (None = direct download)
    'data/raw/brca_rna_rsem.txt': f'{STUDY}/data_mrna_seq_v2_rsem.txt',
    'data/raw/brca_cna_gistic.txt': f'{STUDY}/data_cna.txt',
    'data/raw/c1.all.v2024.1.Hs.symbols.gmt': None,
}

def sha256(path):
    h = hashlib.sha256()
    with open(path, 'rb') as fh:
        for block in iter(lambda: fh.read(1 << 20), b''):
            h.update(block)
    return h.hexdigest()

def curl(url, dest):
    os.makedirs(os.path.dirname(dest), exist_ok=True)
    subprocess.run(['curl', '-L', '--fail', '--silent', '--show-error', '--retry', '6', '--retry-all-errors',
                    '--retry-delay', '5', '-o', dest + '.part', url], check=True)
    os.replace(dest + '.part', dest)

want = {}
for line in open('metadata/checksums.sha256'):
    if line.strip():
        value, path = line.split(); want[path] = value

def ok(dest):
    return os.path.exists(dest) and sha256(dest) == want.get(dest)

todo = [d for d in FILES if not ok(d)]
if any(FILES[d] for d in todo):
    tar = 'data/raw/_study.tar.gz'; print('downloading the study archive (509 MB)', flush=True); curl(TAR_URL, tar)
    with tarfile.open(tar) as t:
        for dest in todo:
            if FILES[dest]:
                with t.extractfile(FILES[dest]) as src, open(dest, 'wb') as out:
                    out.write(src.read())
    os.remove(tar)
if 'data/raw/c1.all.v2024.1.Hs.symbols.gmt' in todo:
    curl(GMT_URL, 'data/raw/c1.all.v2024.1.Hs.symbols.gmt')
bad = [d for d in FILES if not ok(d)]
for d in FILES:
    print('ok' if d not in bad else 'CHECKSUM MISMATCH', d)
sys.exit(1 if bad else 0)
