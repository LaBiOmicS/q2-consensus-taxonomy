#!/usr/bin/env python3
"""Check every entry of the synonym dictionary against LPSN (lpsn.dsmz.de).

Usage: python scripts/check_synonyms_lpsn.py [synonyms.json]

For each ``old -> new`` pair, prints the LPSN nomenclatural/taxonomic status
of both names and flags pairs where LPSN's correct name for ``old`` differs
from ``new`` or ``new`` is not a correct name. Exit status 1 if any pair is
flagged. Names absent from LPSN (GTDB/SILVA placeholders) are reported as
HTTP 404 and must be reviewed by hand. Requests are throttled (0.5 s).
"""
import html
import json
import os
import re
import sys
import time
import urllib.error
import urllib.request

RANK = {'p__': 'phylum', 'c__': 'class', 'o__': 'order', 'f__': 'family',
        'g__': 'genus', 's__': 'species'}
DEFAULT = os.path.join(os.path.dirname(__file__), '..',
                       'q2_consensus_taxonomy', 'lpsn_synonyms.json')
# Deliberate deviations from LPSN, reviewed by hand (2026-11-17).
KNOWN_EXCEPTIONS = {
    'p__Epsilonbacteraeota': 'LPSN merges Campylobacterota into '
                             'Pseudomonadota (heterotypic synonymy); GTDB '
                             'keeps it as a phylum. Only the name is '
                             'harmonized, the circumscription is not.',
    's__Lactobacillus zeae': 'LPSN "preferred name" is Lacticaseibacillus '
                             'zeae (illegitimate, awaiting replacement).',
}
_FIELDS = ('Nomenclatural status:', 'Taxonomic status:', 'Correct name:')
_STOP = re.compile(r' (?:Taxonomic status|Correct name|Preferred name|'
                   r'Synonyms|Type|Risk|Information|Linking|Notes|'
                   r'Analysed|Emendations|Publication)')


def lpsn_status(prefix, name):
    url = (f'https://lpsn.dsmz.de/{RANK[prefix]}/'
           f'{name.lower().replace(" ", "-")}')
    req = urllib.request.Request(url, headers={'User-Agent': 'Mozilla/5.0'})
    try:
        text = urllib.request.urlopen(req, timeout=30).read().decode(
            'utf-8', 'ignore')
    except urllib.error.HTTPError as exc:
        return {'error': f'HTTP {exc.code}'}
    text = re.sub(r'<script.*?</script>|<style.*?</style>', '', text,
                  flags=re.S)
    text = re.sub(r'\s+', ' ', html.unescape(re.sub(r'<[^>]+>', ' ', text)))
    out = {}
    for key in _FIELDS:
        i = text.find(key)
        if i >= 0:
            seg = text[i + len(key):i + len(key) + 120]
            out[key[:-1]] = _STOP.split(seg)[0].strip()
    return out


def main(path):
    with open(path, encoding='utf-8') as fh:
        synonyms = json.load(fh)
    flagged = 0
    for old, new in synonyms.items():
        prefix = old[:3]
        s_old = lpsn_status(prefix, old[3:])
        time.sleep(0.5)
        s_new = lpsn_status(prefix, new[3:])
        time.sleep(0.5)
        correct = s_old.get('Correct name', '')
        new_ok = s_new.get('Taxonomic status', '').startswith('correct name')
        ok = new_ok and (not correct or correct.startswith(new[3:]))
        if not ok and old in KNOWN_EXCEPTIONS:
            print(f'EXC  {old} -> {new}: {KNOWN_EXCEPTIONS[old]}')
            continue
        flagged += not ok
        print(f"{'ok  ' if ok else 'FLAG'} {old} -> {new}")
        print(f'     old: {s_old}')
        print(f'     new: {s_new}')
    print(f'{len(synonyms)} entries, {flagged} flagged')
    return 1 if flagged else 0


if __name__ == '__main__':
    sys.exit(main(sys.argv[1] if len(sys.argv) > 1 else DEFAULT))
