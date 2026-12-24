"""Post hoc audit of the archived MGD profile summaries. Python 3.10+, standard library."""
import argparse
import csv
import hashlib
import io
import itertools
import math
from pathlib import Path
from statistics import median, mean, pstdev
from zipfile import ZipFile, ZIP_DEFLATED

HERE = Path(__file__).resolve().parent
BUNDLE = HERE / 'input' / 'clinical_profile_inputs.zip'
STEMS = {
    'DUAL_AXIS_CLASS_PROFILES': 'd2ab64bdb10945bcaa6709ae93766389b9c5fb763c507d327e51744594221702',
    'DUAL_AXIS_COORDINATES': '2e3c37188ec0b59db4ed5f9a442477a0310aa390ac385c841e4fdfced89ca1f7',
    'PRIMARY_AXIS_BOOTSTRAP_COORDINATES': '656699a0d36852f25b06f8141241919b80ab9142a0640afca84db437d6e142e2',
    'PRIMARY_PROFILE_PAIRWISE': '766098a3039b24f1f7a125375c71cef4448e27178f07153590921af54bd57b63',
}
MODELS = ('aging', 'Awat2_loss', 'Hsd3b6_loss', 'UVB')
HUMAN = 'clinical_MGD'
FAMILIES = MODELS + (HUMAN,)
DEFENSE = ('adaptive_immune', 'innate_neuroimmune', 'interferon_positive_control')
FATE = ('epithelial_barrier_wound', 'lipid_metabolism', 'mitochondrial_oxidative',
        'secretion_proteostasis_ER')
CLASSES = tuple(sorted(DEFENSE + FATE + ('sensory_neuron_injury',)))


def check(condition, message):
    if not condition:
        raise ValueError(message)


def read_source(source, make_bundle):
    raw, manifest = {}, []
    for stem, expected in STEMS.items():
        name = f'MGD_{stem}_V3_2026-09-01.tsv'
        path = 'derived_tables/tables_v3/' + name
        if source.is_dir():
            candidates = [source / path, source / 'tables_v3' / name, source / name]
            data = next(x for x in candidates if x.is_file()).read_bytes()
        else:
            with ZipFile(source) as archive:
                data = archive.read(path)
        digest = hashlib.sha256(data).hexdigest()
        check(digest == expected, f'Input differs from the archived table: {path}')
        raw[path] = data
        manifest.append((path, len(data), digest))
    if make_bundle:
        BUNDLE.parent.mkdir(parents=True, exist_ok=True)
        with ZipFile(BUNDLE, 'x', compression=ZIP_DEFLATED) as z:
            for path, data in raw.items():
                z.writestr(path, data)
    return {stem: list(csv.DictReader(io.StringIO(data.decode('utf-8-sig')), delimiter='\t'))
            for stem, data in zip(STEMS, raw.values())}, manifest


def make_axes(row):
    return (float(row['defense_axis']), float(row['epithelial_fate_axis']))


def check_equal(first, second, label):
    check(math.isclose(first, second, rel_tol=1e-10, abs_tol=1e-10), f'Mismatch in {label}')


def rank_to_clinical(points):
    distances = {m: math.dist(points[m], points[HUMAN]) for m in MODELS}
    check(all(map(math.isfinite, distances.values())), 'Non-finite distance')
    ordered = sorted(distances, key=distances.get)
    check(len(set(distances.values())) == len(MODELS), 'Tied ranks require explicit handling')
    return {m: (distances[m], ordered.index(m) + 1) for m in MODELS}


def write_tsv(dest, name, headers, rows):
    with (dest / name).open('w', encoding='utf-8', newline='') as f:
        out = csv.writer(f, delimiter='\t', lineterminator='\n')
        out.writerow(headers.split())
        out.writerows(rows)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--source', type=Path, default=BUNDLE, help='Archived ZIP or extracted folder')
    ap.add_argument('--output', type=Path, default=HERE / 'tables', help='Destination for TSV output')
    ap.add_argument('--make-bundle', action='store_true', help='Create a fresh compact input archive')
    args = ap.parse_args()
    tables, manifest = read_source(args.source, args.make_bundle)
    effects, z = {f: {} for f in FAMILIES}, {f: {} for f in FAMILIES}
    for row in tables['DUAL_AXIS_CLASS_PROFILES']:
        f, k = row['profile_label'], row['module_class']
        if f in FAMILIES:
            check(k not in z[f], 'Duplicate class')
            if f in ('UVB', HUMAN):
                check(row['effect_scale'].startswith('median_frozen_term_NES'), 'Unexpected NES scale')
            effects[f][k], z[f][k] = float(row['class_effect']), float(row['within_profile_z'])
    observed = {}
    for f in FAMILIES:
        check(set(z[f]) == set(CLASSES), f'Missing class in {f}')
        center, spread = mean(effects[f].values()), pstdev(effects[f].values())
        for k in CLASSES:
            check_equal(z[f][k], (effects[f][k] - center) / spread, f'{f} class z')
        observed[f] = tuple(median(z[f][k] for k in group) for group in (DEFENSE, FATE))
        saved, = [make_axes(r) for r in tables['DUAL_AXIS_COORDINATES'] if r['profile_label'] == f]
        for x, y in zip(observed[f], saved):
            check_equal(x, y, f'{f} composite scores')
    full = {f: [z[f][k] for k in CLASSES] for f in FAMILIES}
    d2, d8 = rank_to_clinical(observed), rank_to_clinical(full)
    cosine = {}
    for f, g in itertools.combinations(FAMILIES, 2):
        original, = [r for r in tables['PRIMARY_PROFILE_PAIRWISE'] if {r['family_1'], r['family_2']} == {f, g}]
        a, b = full[f], full[g]
        cos = sum(x*y for x, y in zip(a, b)) / (math.hypot(*a) * math.hypot(*b))
        check_equal(cos, float(original['cosine_similarity_8class']), 'S7 cosine')
        check_equal(math.dist(a, b), float(original['euclidean_distance_8class']), 'S7 eight classes')
        check_equal(math.dist(observed[f], observed[g]), float(original['euclidean_distance_2axis']), 'S7 two axes')
        if g == HUMAN:
            cosine[f] = cos
    draws = {}
    for row in tables['PRIMARY_AXIS_BOOTSTRAP_COORDINATES']:
        i, f = int(row['iteration']), row['profile_label']
        points = draws.setdefault(i, {})
        check(f in FAMILIES and f not in points, 'Unexpected or duplicated family in a draw')
        points[f] = make_axes(row)
    check(set(draws) == set(range(1, 10001)), 'Missing or extra archived iterations')
    counts = {f: [0] * 4 for f in MODELS}
    for points in draws.values():
        check(set(points) == set(FAMILIES), 'Incomplete draw')
        for f, (_, rank) in rank_to_clinical(points).items():
            counts[f][rank - 1] += 1
    n = len(draws)
    omissions = []
    for omit in CLASSES:
        subset = {f: [z[f][k] for k in CLASSES if k != omit] for f in FAMILIES}
        ranks = rank_to_clinical(subset)
        omissions.extend((omit, f, *ranks[f]) for f in MODELS)
    dest = args.output
    dest.mkdir(parents=True, exist_ok=True)
    write_tsv(dest, 'observed_distances.tsv', 'family distance_2axis rank_2axis distance_8class rank_8class cosine_8class nearest_2axis_count resamples nearest_2axis_fraction',
              [(f, *d2[f], *d8[f], cosine[f], counts[f][0], n, counts[f][0]/n) for f in MODELS])
    write_tsv(dest, 'uvb_clinical_classes.tsv', 'module_class uvb_median_nes clinical_median_nes uvb_within_profile_z clinical_within_profile_z',
              [(k, effects['UVB'][k], effects[HUMAN][k], z['UVB'][k], z[HUMAN][k]) for k in CLASSES])
    write_tsv(dest, 'two_axis_resample_ranks.tsv', 'family rank_1_count rank_2_count rank_3_count rank_4_count resamples nearest_2axis_fraction',
              [(f, *counts[f], n, counts[f][0]/n) for f in MODELS])
    write_tsv(dest, 'class_omission_ranks.tsv', 'omitted_class family distance_7class rank_7class', omissions)
    write_tsv(dest, 'input_manifest.tsv', 'archive_member bytes sha256', manifest)
    print(f'All ten S7 pairs matched. {n} complete archived draws, {len(CLASSES)} class omissions, no ties.')


if __name__ == '__main__':
    main()
