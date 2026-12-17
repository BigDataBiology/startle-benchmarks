"""Extract standard GFF3 start tables from pinned supplementary files.

Used by ``bench.datasets.fetch_source`` when a URL in ``data/sources.tsv`` has
the form ``<url>#extract=<name>``. The raw downloaded file is verified against
the pinned SHA-256 checksum and cached in ``external/archives/`` before the
extractor writes the resulting GFF3 into ``external/genomes/<id>/``.
"""

from pathlib import Path
import xml.etree.ElementTree as ET
import zipfile

_XLSX_NS = {'s': 'http://schemas.openxmlformats.org/spreadsheetml/2006/main'}
_REL_ID = '{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id'


def read_xlsx_sheet(path: Path, sheet_name: str) -> list[dict[str, str]]:
    """Read one worksheet from an ``.xlsx`` workbook as a list of ``{col_letter: value}`` dicts."""
    with zipfile.ZipFile(path) as z:
        wb = ET.fromstring(z.read('xl/workbook.xml'))
        shared: list[str] = []
        if 'xl/sharedStrings.xml' in z.namelist():
            ss = ET.fromstring(z.read('xl/sharedStrings.xml'))
            shared = [
                ''.join(t.text or '' for t in si.findall('.//s:t', _XLSX_NS))
                for si in ss.findall('s:si', _XLSX_NS)
            ]
        rels = {
            r.attrib['Id']: r.attrib['Target']
            for r in ET.fromstring(z.read('xl/_rels/workbook.xml.rels'))
        }
        target = None
        for sheet in wb.findall('.//s:sheet', _XLSX_NS):
            if sheet.attrib.get('name') == sheet_name:
                target = 'xl/' + rels[sheet.attrib[_REL_ID]].lstrip('/')
                break
        if target is None or target not in z.namelist():
            raise ValueError(f'Worksheet {sheet_name!r} not found in {path}')

        root = ET.fromstring(z.read(target))
        rows: list[dict[str, str]] = []
        for row in root.findall('.//s:sheetData/s:row', _XLSX_NS):
            rec: dict[str, str] = {}
            for cell in row.findall('s:c', _XLSX_NS):
                col = ''.join(ch for ch in cell.attrib['r'] if ch.isalpha())
                ctype = cell.attrib.get('t')
                v = cell.find('s:v', _XLSX_NS)
                if v is None:
                    is_el = cell.find('s:is', _XLSX_NS)
                    val = (
                        ''.join(t.text or '' for t in is_el.findall('.//s:t', _XLSX_NS))
                        if is_el is not None else ''
                    )
                elif ctype == 's':
                    val = shared[int(v.text)]
                else:
                    val = v.text or ''
                rec[col] = val
            rows.append(rec)
        return rows


def _sanitize_attr(val: str) -> str:
    return val.replace(';', '_').replace('=', '_').replace('\n', ' ').strip()


def extract_synech_6803_nterm(raw_path: Path, dest: Path) -> None:
    """Extract MS-confirmed non-tryptic N-terminal starts for Synechocystis sp. PCC 6803.

    Source: Hadjeras et al., Nature Communications (2026), DOI 10.1038/s41467-026-79174-5,
    Supplementary Data 1 (41467_2026_79174_MOESM3_ESM.xlsx), sheet 'Table S2'.

    Keeps rows with Confirmed N-term == 'Yes' and no preceding tryptic cleavage
    (K/R before start codon), using the proteogenomic confirmed start coordinate
    (Custom iPtgxDB Start, falling back to Standard iPtgxDB Start). Entries whose
    proteogenomic start maps to a distant paralog copy or wraps across the circular
    origin (>1000 bp shift from the Kazusa start or inverted bounds) are omitted.
    """
    rows = read_xlsx_sheet(raw_path, 'Table S2')
    if len(rows) < 4:
        raise ValueError(f'Unexpected Table S2 layout in {raw_path}')
    header = rows[2]
    expected = {
        'B': 'Genome', 'E': 'Start', 'F': 'Stop', 'G': 'Strand', 'H': 'Locus_tag',
        'N': 'N-term', 'O': 'Start', 'Y': 'KZS start corrected',
        'AB': 'Tryptic', 'AD': 'Start', 'AQ': 'Tryptic',
    }
    for col, name in expected.items():
        if header.get(col, '').strip() != name:
            raise ValueError(
                f'Unexpected Table S2 header at column {col}: expected {name!r}, got {header.get(col)!r}'
            )

    lines = ['##gff-version 3\n']
    for r in rows[3:]:
        if r.get('N', '').strip() != 'Yes':
            continue
        if r.get('AB', '').strip().lower() == 'yes' or r.get('AQ', '').strip().lower() == 'yes':
            continue
        seqid = r.get('B', '').strip()
        strand = r.get('G', '').strip()
        if not seqid or strand not in ('+', '-'):
            continue
        kzs_left = int(r['E'])
        kzs_right = int(r['F'])
        pg_start_str = r.get('O', '').strip() or r.get('AD', '').strip()
        if not pg_start_str:
            continue
        pg_start = int(pg_start_str)
        kzs_start = kzs_left if strand == '+' else kzs_right
        if abs(pg_start - kzs_start) > 1000:
            # Cross-paralog protein-group coordinate or circular-origin wrap.
            continue
        if strand == '+':
            left, right = pg_start, kzs_right
        else:
            left, right = kzs_left, pg_start
        if left < 1 or right < left:
            continue
        locus_tag = _sanitize_attr(r.get('H', '') or f'{seqid}_{left}_{right}')
        peptide = _sanitize_attr(r.get('Z', '') or r.get('AO', ''))
        corrected = 'yes' if r.get('Y', '').strip() == 'Yes' else 'no'
        attrs = f'ID={locus_tag};nterm_peptide={peptide};kzs_corrected={corrected}'
        lines.append(f'{seqid}\tHadjeras2026\tCDS\t{left}\t{right}\t.\t{strand}\t0\t{attrs}\n')

    dest.write_text(''.join(lines))


EXTRACTORS = {
    'synech_6803_nterm': extract_synech_6803_nterm,
}


def run(name: str, raw_path: Path, dest: Path) -> None:
    if name not in EXTRACTORS:
        raise ValueError(f'Unknown extractor {name!r} (known: {", ".join(sorted(EXTRACTORS))})')
    EXTRACTORS[name](raw_path, dest)
