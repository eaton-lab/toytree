"""Freeze empirical and 10,000-site controls before examining their outcomes.

Run only when no benchmark is active. Empirical truth is deliberately absent;
the shared worker/checker must support null truth before these cases are run.
"""
import hashlib
import json
from pathlib import Path
import toytree

base = Path(__file__).parent / 'inputs'
base.mkdir(exist_ok=True)
rows = []
initial = dict(base_frequencies=[.3, .2, .15, .35], kappa=3)
for name in ('woodmouse', 'laurasiatherian'):
    fasta = Path('validation/empirical_search') / f'{name}.fasta'
    prior = json.loads((fasta.parent / 'runs' / f'{name}-distance-large.json').read_text())
    alignment = toytree.io.read_alignment(fasta)
    rows.append(dict(dataset=f'empirical-{name}',taxa=alignment.nseqs,sites=alignment.nsites,
        model='HKY85', starting_parameters=initial, generating_parameters=initial,
        parameter_note='Empirical data: these are initialization values, not generating values.',
        alpha=None,truth=None,start=prior['start_tree'],fasta=str(fasta.resolve()),
        sha256=hashlib.sha256(fasta.read_bytes()).hexdigest(),
        provenance='validation/empirical_search/PLAN.md and data_sources.txt'))
primary = json.loads(Path('validation/fast_search/inputs/manifest.json').read_text())
for source in (primary[0], primary[2]):
    tree = toytree.tree(source['truth'])
    model = toytree.infer.NucleotideModel(source['model'], **source['generating_parameters'])
    mixture = toytree.infer.SiteRateMixture.discrete_gamma(source['alpha']) if source['alpha'] else None
    alignment = tree.pcm.simulate_sequence_alignment(10000,model=model,rate_mixture=mixture,
        seed=source['seed']+7,return_type='alignment')
    label = source['dataset']+'-10000-sites'
    path = base / (label+'.fasta')
    alignment.write(path,format='fasta')
    row = dict(source,dataset=label,sites=10000,fasta=str(path.resolve()),
        sha256=hashlib.sha256(path.read_bytes()).hexdigest())
    rows.append(row)
(base/'manifest.json').write_text(json.dumps(rows,indent=2)+'\n')
