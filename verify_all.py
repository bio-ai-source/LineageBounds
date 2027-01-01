"""Recompute every table and figure of the article from the released inputs, without network access.

python -B verify_all.py [--quick]
The package is copied to a temporary folder, all derived tables are deleted there and
rebuilt, and each one is compared with the released file. --quick skips the 4,999
redistributions and the figures. The fitted LineageOT coupling and null-calibration archive are fixed inputs by default.
"""
from pathlib import Path
from tempfile import TemporaryDirectory, gettempdir
from time import time
import os
import shutil
import subprocess
import sys
import pandas as pd

ROOT = Path(__file__).resolve().parent
QUICK = '--quick' in sys.argv
ENV = dict(os.environ, OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1', MKL_NUM_THREADS='1', PYTHONDONTWRITEBYTECODE='1', PYTHONHASHSEED='0')
ENV.pop('PYTHONSAFEPATH', None)  # Each program imports modules from its own folder.
# Numerical agreement required of rebuilt tables. The two-state estimates end in a pattern search
# whose last digits depend on the processor and the linear-algebra library, so the estimator
# tables use separate relative and absolute tolerances.
TOLERANCE = dict(rtol=2e-9, atol=2e-10)
LOOSE = {'estimators/results/': dict(rtol=1e-5, atol=1e-6)}
# Command and the tables that it produces, in order of dependence.
STEPS = [
    ('atlas/profiles.py', 'atlas/results/{profiles,definitions,branches,family_map}.csv'),
    ('atlas/rna.py', 'atlas/results/rna_{genes,labels,mapping,profiles,summary}.csv'),
    ('atlas/supported.py', 'atlas/results/rna_supported.csv'),
    ('atlas/tissue.py', 'atlas/results/{intestinal_screen,tissue_bins,tissue_genes,tissue_matches}.csv'),
    ('atlas/design.py', 'atlas/results/design_{budgets,case_curves,cases,profiles50}.csv'),
    ('epic/epic.py --write', 'epic/{epic_bounds,epic_domains,epic_families,epic_roster,epic_summary,HLH1_cells,HLH1_series}.csv*'),
    ('tissue_checks/somatic_rna.py --write', 'tissue_checks/{cell_types,comparisons,somatic_genes,strata,type_stratum_counts}.csv*'),
    ('molecular1/analysis.py', 'molecular1/{cells,branches,sensitivity}.csv'),
    ('molecular1/cascade.py', 'molecular1/{cascade_cells,cascade_summary}.csv'),
    ('molecular/analysis.py', 'molecular/{summary,profiles,branches,sisters,sister_summary,sister_genes}.csv'),
    ('molecular/common.py', 'molecular/{common,common_cells}.csv'),
    ('shared/analysis.py', 'shared/{summary,panels,unique,literal}.csv'),
    ('shared/relaxation.py', 'shared/relaxation.csv'),
    ('shared/pal_hlh.py', 'shared/{pal_hlh,pal_hlh_families}.csv'),
    ('shared/genes.py', 'shared/{genes,gene_summary}.csv'),
    ('comparison/analyze.py comparison/results', 'comparison/results/{protein,promoter,frontiers}.csv'),
    ('comparison/lineage.py comparison/results', 'comparison/results/{ABarapa,ABarapa_names}.csv'),
    ('comparison/check.py', ''),
    ('organization/organize.py --write', 'organization/{profiles,totals}.csv'),
    ('organization/robust.py --write', 'organization/{concentration,concentration_summary}.csv'),
    ('organization/sensitivity.py --write', 'organization/sensitivity.csv'),
    ('organization/alleles.py --write', 'organization/alr1_families.csv'),
    ('organization/alr1_rna.py', 'organization/{alr1_rna,alr1_rna_summary}.csv'),
    ('organization/recurrence.py', 'organization/recurrence.csv'),
    ('organization/unlabeled.py --write', 'organization/unlabeled.csv'),
    ('calibration/concentration_null.py --write' if '--simulate' in sys.argv else 'calibration/concentration_null.py', 'calibration/results/concentration_null.csv' if '--simulate' in sys.argv else ''),
    ('partial/study.py --write', 'partial/{profiles,limits,hlh2_limits,hlh2_power}.csv'),
    ('partial/contrast.py --write', 'partial/{joint_designs,pair_design}.csv'),
    ('partial/check.py', ''),
    ('transcriptome/transcriptome.py --write', 'transcriptome/results/{activation,capture,genes,ladder,landmarks,processes,range,rankings,reporters,summary}.csv'),
    ('transcriptome/ephrin.py', 'transcriptome/results/ephrin.csv'),
    ('atlas/origins.py', 'atlas/results/{onsets,founder_rna,founder_genes}.csv'),
    ('molecular/timing.py', 'molecular/{timing,timing_genes,timing_families}.csv'),
    ('atlas/allowances.py', 'atlas/results/allowances.csv'),
    ('estimators/compare.py --write', 'estimators/results/{ancestor_accuracy,genes,reporters,scores}.csv'),
    ('systems/systems.py --write', 'systems/results/{fields,summary}.csv'),
    ('barcoding/barcoding.py --write', 'barcoding/results/{curves,summary,populations}.csv'),
    ('tables/tables.py', 'tables/output/{Table_1,'+','.join(f'Supplemental_Table_S{i}' for i in range(1, 13))+'}.csv'),
    ('theory/enumerate_cases.py --write', 'theory/cases.csv'),
    ('theory/check_module.py', ''),
]


def expand(pattern):
    if '{' not in pattern:
        return [pattern] if pattern else []
    head, rest = pattern.split('{')
    names, tail = rest.split('}')
    return [head+n+tail for n in names.split(',')]


def main():
    begin = time()
    temp_root = Path(gettempdir()).resolve()
    if temp_root.is_relative_to(ROOT):
        temp_root = ROOT.parent
    with TemporaryDirectory(dir=temp_root) as scratch:
        copy = Path(scratch)/'package'
        shutil.copytree(ROOT, copy, ignore=lambda d, names: [x for x in names if x in ('__pycache__', 'Source_Data.xlsx') or Path(d).name == 'figures' and x == 'output'])
        compared = 0
        for command, pattern in STEPS:
            if QUICK and 'organize' in command:
                command, pattern = command.replace('--write', '--quick'), ''
            files = [f for p in expand(pattern) for f in sorted(copy.glob(p))]
            assert len(files) == len(expand(pattern)), pattern
            for f in files:
                f.unlink()
            start = time()
            run = subprocess.run([sys.executable, '-B', *command.split()], cwd=copy, env=ENV, capture_output=True, text=True)
            if run.returncode:
                print(run.stdout[-3000:], run.stderr[-3000:])
                raise SystemExit('Failed: '+command)
            for f in files:
                a, b = (pd.read_csv(p, keep_default_na=False, low_memory=False) for p in (f, ROOT/f.relative_to(copy)))
                name = f.relative_to(copy).as_posix()
                limits = next((v for k, v in LOOSE.items() if name.startswith(k)), TOLERANCE)
                pd.testing.assert_frame_equal(a, b, check_dtype=False, obj=name, **limits)
            compared += len(files)
            print(f'{time()-start:7.1f} s  {command:45s} {len(files)} tables identical' if files else f'{time()-start:7.1f} s  {command:45s} passed', flush=True)
        for name in ['Table_1'] + [f'Supplemental_Table_S{i}' for i in range(1,13)]:
            frag = Path('tables/output') / (name+'.tex')
            assert (copy/frag).read_text() == (ROOT/frag).read_text(), f'Different table rows: {name}'
        print('         All 13 formatted table bodies match', flush=True)
        if not QUICK:
            for script in [f'figure{i}.py' for i in range(1, 7)]+['supplemental.py']:
                subprocess.run([sys.executable, '-B', 'figures/'+script, str(copy/'drawn')], cwd=copy, env=ENV, check=True, capture_output=True)
            assert len(list((copy/'drawn').glob('*.pdf'))) == 13
            print('         13 figures drawn', flush=True)
            subprocess.run([sys.executable, '-B', 'figures/source_data.py'], cwd=copy, env=ENV, check=True)
            assert (copy/'Source_Data.xlsx').is_file()
    print(f'ALL CHECKS PASSED: {compared} tables rebuilt and compared in {time()-begin:.0f} s')


if __name__ == '__main__':
    main()
