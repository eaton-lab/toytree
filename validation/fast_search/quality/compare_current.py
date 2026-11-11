"""Audit new fast outputs against the frozen quality references, not their times.

Run after all timing workloads finish. Never treat reference-only timings from
another snapshot as a matched performance comparison.
"""
import csv
import hashlib
import json
import sys
from pathlib import Path
import numpy as np
import toytree
from toytree.infer.src._shared._sequence_search_config import SearchConfig, search_configuration

base = Path(__file__).parent
current = Path(sys.argv[1])
references = base / 'results'
cases = json.loads((base/'inputs/manifest.json').read_text())
rows = []


def read_result(path, mode, alignment, truth):
    if not path.exists():
        failure = path.with_suffix('.failure.json')
        return dict(success=False, missing=str(path), failure=json.loads(failure.read_text()) if failure.exists() else None)
    if mode == 'phangorn':
        with path.open() as handle:
            record = next(csv.DictReader(handle, delimiter='\t'))
        frequencies = [float(record[k]) for k in ('A','C','G','T')]
        rates = [float(record[k]) for k in ('AC','AG','AT','CG','CT','GT')]
        alpha = None if record['alpha']=='NA' else float(record['alpha'])
        success = True
    else:
        record = json.loads(path.read_text())
        if record.get('failed') or not record.get('complete') or record.get('errors'):
            return dict(success=False, record=record)
        frequencies, rates, alpha = record['frequencies'], record['exchangeabilities'], record['alpha']
        success = True
    model = toytree.infer.NucleotideModel('GTR',base_frequencies=frequencies,exchangeabilities=rates)
    mixture = toytree.infer.SiteRateMixture.discrete_gamma(alpha) if alpha is not None else None
    tree = toytree.tree(record['tree'])
    with search_configuration(SearchConfig()):
        score = toytree.infer.sequence_tree_loglikelihood(tree, alignment, model=model,rate_mixture=mixture)
    np.testing.assert_allclose(score,float(record['score']),atol=1e-6,rtol=1e-10)
    return dict(success=success,score=float(score),tree=record['tree'],rf_to_truth=tree.distance.get_treedist_rf(truth))


for case in cases:
    fasta = Path(case['fasta'])
    assert hashlib.sha256(fasta.read_bytes()).hexdigest() == case['sha256']
    alignment = toytree.io.read_alignment(fasta)
    truth = toytree.tree(case['truth'])
    row = dict(dataset=case['dataset'],scenario=case['scenario'],outcomes={})
    for mode in ('fast','standard','phangorn'):
        folder = current if mode=='fast' else references
        extension = 'tsv' if mode=='phangorn' else 'json'
        path = folder/f"{case['dataset']}-{mode}-0.{extension}"
        row['outcomes'][mode] = read_result(path,mode,alignment,truth)
    row['usable'] = all(r['success'] for r in row['outcomes'].values())
    if row['usable']:
        fast = row['outcomes']['fast']
        for mode in ('standard','phangorn'):
            reference = row['outcomes'][mode]
            tolerance = 1e-6 + 1e-10*abs(reference['score'])
            row[f'fast_minus_{mode}'] = fast['score']-reference['score']
            row[f'lower_than_{mode}'] = row[f'fast_minus_{mode}'] < -tolerance
            row[f'fast_vs_{mode}_rf'] = toytree.tree(fast['tree']).distance.get_treedist_rf(toytree.tree(reference['tree']))
    rows.append(row)
report = dict(current_results=str(current),frozen_reference_results=str(references),
    timing_comparison=False,rows=rows,usable=sum(r['usable'] for r in rows),
    lower_than_standard=sum(r.get('lower_than_standard',False) for r in rows),
    lower_than_phangorn=sum(r.get('lower_than_phangorn',False) for r in rows))
(current/'quality-summary.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps({k:v for k,v in report.items() if k!='rows'},indent=2))
