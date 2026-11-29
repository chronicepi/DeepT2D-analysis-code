from pathlib import Path
import argparse
import json
import os
import shutil
import subprocess
import sys


def main():
    repo = Path(__file__).resolve().parents[1]
    code = repo / '05_analysis/T2D_9predictor_UKB'
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('mode', choices=['revision', 'figures', 'check-41'])
    p.add_argument('--baseline', type=Path)
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--data-root', type=Path, default=os.getenv('T2D9_PROJECT_ROOT'))
    p.add_argument('--ukb-structured', type=Path, default=os.getenv('T2D9_UKB_STRUCTURED_DIR'))
    p.add_argument('--prepared', action='store_true', help='Use prerequisites already in output; skip copying')
    p.add_argument('--bootstrap', type=int, default=1000)
    p.add_argument('--workers', type=int, default=1)
    p.add_argument('--rscript', default=os.getenv('T2D9_RSCRIPT', 'Rscript'))
    p.add_argument('--python', default=os.getenv('T2D9_PYTHON', sys.executable))
    p.add_argument('--figure-python', default=os.getenv('T2D9_FIGURE_PYTHON', sys.executable))
    p.add_argument('--comparator-mode', choices=['published'], default='published')
    p.add_argument('--supplementary', action='store_true')
    p.add_argument('--skip-figures', action='store_true')
    p.add_argument('--interval-fast', action='store_true', help='Requires Rcpp and a working C++ compiler')
    p.add_argument('--dry-run', action='store_true', help='Print the plan; do not copy or execute anything')
    a = p.parse_args()
    a.output = a.output.resolve()
    if a.output == repo or repo in a.output.parents:
        p.error('Output must be outside the code repository')
    if a.bootstrap < 2 or a.workers < 1:
        p.error('Bootstrap must be at least 2 and workers at least 1')
    if a.mode == 'figures':
        if not a.baseline: p.error('Figures require --baseline with completed analysis results')
        command = [a.figure_python, str(repo/'05_analysis/analysis_updates/run_figures.py'),
                   '--results', str(a.baseline.resolve()), '--output', str(a.output), '--rscript', a.rscript]
        if a.supplementary: command += ['--supplementary']
        if a.dry_run: print(json.dumps(command)); return
        subprocess.run(command, check=True)
        return
    if not a.data_root: p.error('Numerical analysis requires --data-root or T2D9_PROJECT_ROOT')
    if not a.prepared and not a.baseline: p.error('Provide --baseline or --prepared')
    if a.baseline:
        a.baseline = a.baseline.resolve()
        if a.output == a.baseline or a.baseline in a.output.parents or a.output in a.baseline.parents:
            p.error('Baseline and output must be separate, non-nested directories')
    steps = []
    def r(name, **env):
        steps.append((name, [a.rscript, '--vanilla', str(code/'scripts'/f'{name}.R')], env))
    def score(folder):
        steps.append(('score_'+folder, [a.python, str(code/'benchmark/score_deepsurv.py'),
                     '--model','deepsurv_england','--in-dir',str(a.output/folder/'predictor_csv'),
                     '--out-dir',str(a.output/folder/'deept2d_scores')], {}))
    r('13_build_comparators')
    r('35_build_deept2d_bundle')
    r('41_revision_analysis')
    if a.mode == 'revision':
        r('41b_china_frozen_vs_published'); r('46_frozen_meta'); r('49_gain_metrics')
        for name in ['14_main_comparison','15_meta_analysis','16_clinical_utility',
                     '20_decomposition','21_interpretation','09_transfer_learning',
                     '19_sensitivity_interval_main']:
            r(name)
        r('14_main_comparison', T2D9_HORIZON='3', T2D9_MAIN_TAG='_J4_3year')
        r('14_main_comparison', T2D9_AGE_MIN='45', T2D9_MAIN_TAG='_J5_age45')
        r('23_sensitivity_J6_dftj_first_detected'); r('25_sensitivity_J7_fasting')
        r('22_sensitivity_J3_keep_hba1c', T2D9_J3_STAGE='build')
        score('21_sensitivity_J3_keep_hba1c')
        r('22_sensitivity_J3_keep_hba1c', T2D9_J3_STAGE='run')
        r('26_sensitivity_J8_multiple_imputation', T2D9_J8_STAGE='build')
        score('25_sensitivity_J8_multiple_imputation')
        r('26_sensitivity_J8_multiple_imputation', T2D9_J8_STAGE='run')
        r('17_learning_curve')
        steps.append(('interpret_deepsurv', [a.python,str(code/'benchmark/interpret_deepsurv.py')],
                     {'T2D9_ZOO_MODEL':'deepsurv_england'}))
    if a.dry_run:
        print(json.dumps({'mode':a.mode,'comparator_mode':a.comparator_mode,
                          'bootstrap':a.bootstrap,'steps':[{'name':n,'command':c,'env':e} for n,c,e in steps]},indent=2))
        return
    if not a.data_root.is_dir(): p.error('Data root does not exist')
    required = ['00_cohorts','01_UKB_development','06_model_zoo','32_DeepT2D']
    source = a.output if a.prepared else a.baseline
    for folder in required:
        if not (source/folder).is_dir(): p.error('Missing prepared input: '+folder)
    if not a.prepared:
        a.output.mkdir(parents=True, exist_ok=False)
        for folder in required+['11_competing_risk','12_comparators','33_internal_validation','model_benchmark']:
            if (source/folder).exists(): shutil.copytree(source/folder,a.output/folder)
        (a.output/'41_revision').mkdir()
        for file in (source/'41_revision').glob('scotland_wales_*.csv'):
            shutil.copy2(file,a.output/'41_revision'/file.name)
    else:
        if (a.output/'RUN_COMPLETED.txt').exists(): p.error('Prepared output has already completed')
    env = dict(os.environ)
    if os.name == 'nt':
        env['LC_ALL'] = 'English_United States.utf8'
        env['LANG'] = 'English_United States.utf8'
    for key in ['T2D9_HORIZON','T2D9_AGE_MIN','T2D9_MAIN_TAG','TOPICS6_PRIOR_RESULTS','TOPICS6_STEP']:
        env.pop(key,None)
    env.update(T2D9_CODE_ROOT=str(code), T2D9_OUTPUT_DIR=str(a.output),
               T2D9_PROJECT_ROOT=str(a.data_root.resolve()),T2D9_WORKERS=str(a.workers),
               T2D9_REFINE_MODE='raw', T2D9_DECOMP_REF='QDiabetesC',
               T2D9_COMPARATOR_MODE=a.comparator_mode,T2D9_INTERVAL_FAST=str(int(a.interval_fast)))
    if a.ukb_structured: env['T2D9_UKB_STRUCTURED_DIR']=str(a.ukb_structured.resolve())
    for key in ['N_BOOT','N_INTERNAL_BOOT','N_DECOMP_BOOT','N_COMPARISON_BOOT',
                'N_UTILITY_BOOT','N_TRANSFER_BOOT','N_INTERVAL_BOOT']:
        env['T2D9_'+key]=str(2 if a.mode=='check-41' else a.bootstrap)
    logs=a.output/'logs';logs.mkdir(exist_ok=True)
    (a.output/'RUN_PLAN.json').write_text(json.dumps({'comparator_mode':a.comparator_mode,
      'bootstrap':a.bootstrap,'steps':[n for n,_,_ in steps]},indent=2),encoding='utf-8')
    for index,(name,command,overrides) in enumerate(steps,1):
        print(f'{index}/{len(steps)}: {name}',flush=True)
        with (logs/f'{index:02d}_{name}.log').open('w',encoding='utf-8') as log:
            subprocess.run(command,cwd=code,env={**env,**overrides},stdout=log,stderr=subprocess.STDOUT,check=True)
    if a.mode=='revision' and not a.skip_figures:
        command=[a.figure_python,str(repo/'05_analysis/analysis_updates/run_figures.py'),
                 '--results',str(a.output),'--output',str(a.output.with_name(a.output.name+'_figures')),
                 '--rscript',a.rscript]
        if a.supplementary: command+=['--supplementary']
        subprocess.run(command,env=env,check=True)
    (a.output/'RUN_COMPLETED.txt').write_text('Completed '+a.mode+'\n',encoding='utf-8')


if __name__=='__main__':
    main()
