from pathlib import Path
import argparse
import csv
import json
import os
import shutil
import subprocess
import sys


def main():
    here=Path(__file__).resolve().parent
    repo=here.parents[1]
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--project',type=Path,default=repo,help='Repository root for the IPCW functions')
    p.add_argument('--results',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--gains',type=Path,help='Existing cumulative-gains aggregate directory; otherwise compute from predictions')
    p.add_argument('--rscript',default=os.getenv('T2D9_RSCRIPT','Rscript'))
    p.add_argument('--only',nargs='+',type=int,choices=range(1,6),default=[1,2,3,4,5])
    p.add_argument('--supplementary',action='store_true')
    a=p.parse_args()
    a.results=a.results.resolve(strict=True); a.output=a.output.resolve()
    if a.output==a.results or a.results in a.output.parents or a.output in a.results.parents:
        p.error('Inputs and outputs must be separate, non-nested directories')
    if a.output==repo or repo in a.output.parents: p.error('Output must be external to the repository')
    def require_policy(folder):
        file=folder/'comparator_policy.csv'
        if not file.exists(): p.error('Published-coefficient comparator metadata are required; missing '+str(file))
        with file.open(encoding='utf-8-sig',newline='') as f: rows=list(csv.DictReader(f))
        models={'QDiabetes','QDiabetesC','TOPICS6','ARIC','FOS','CDRS','NCDRS'}
        if {r.get('Model') for r in rows}!=models or any(r.get('Coefficient_source')!='published' for r in rows):
            p.error('Results do not document seven published-coefficient comparators')
    if 3 in a.only or a.supplementary: require_policy(a.results/'16_learning_curve')
    if 5 in a.only: require_policy(a.results/'15_clinical_utility')
    if a.supplementary:
        require_policy(a.results/'19_decomposition')
        for cohort in ['ELSA_2008','HRS_2016','DFTJ_2013','CHNS_2009','CHARLS_2011']:
            require_policy(a.results/'13_main_comparison'/cohort)
    a.output.mkdir(parents=True,exist_ok=False)
    env=dict(os.environ)
    if os.name=='nt':
        env['LC_ALL']='English_United States.utf8'
        env['LANG']='English_United States.utf8'
    def run(cmd): subprocess.run([str(v) for v in cmd],env=env,check=True)
    if 4 in a.only:
        if a.gains: gains=a.gains.resolve(strict=True)
        else:
            gains=a.output/'gains_data'
            run([a.rscript,'--vanilla',here/'analysis/compute_cumulative_gains.R',a.project.resolve(),a.results,gains])
    for n in dict.fromkeys(a.only):
        out=a.output/'by_figure'/f'Figure{n}'; out.parent.mkdir(exist_ok=True)
        command=[sys.executable,here/'figures'/f'plot_figure{n}.py','--results',a.results,'--output',out]
        if n==4: command+=['--analysis',gains]
        run(command)
        for ext in ['png','pdf','tif']: shutil.copy2(out/f'Figure{n}.{ext}',a.output/f'Figure{n}.{ext}')
    if a.supplementary:
        supplementary_data=a.output/'supplementary_data';supplementary_data.mkdir()
        run([sys.executable,here/'analysis/export_calibration_deciles.py','--results',a.results,
             '--output',supplementary_data/'fixed_calibration_deciles.csv'])
        scripts=['plot_S2_fixed_calibration','plot_S3_ALE','plot_S4_learning','plot_S5_fixed_dca',
                 'plot_updated_discrimination','plot_updated_calibration_ale','plot_decomposition_modelC']
        parent=a.output/'supplementary';parent.mkdir()
        for name in scripts:
            cmd=[sys.executable,here/'figures'/f'{name}.py','--output',parent/name]
            cmd+=['--results',supplementary_data if name=='plot_S2_fixed_calibration' else a.results]
            run(cmd)
    (a.output/'COMPLETED.txt').write_text('All requested figures completed\n',encoding='utf-8')
    (a.output/'figure_selection.json').write_text(json.dumps({'main_figures':a.only,'supplementary':a.supplementary},indent=2),encoding='utf-8')


if __name__=='__main__':main()
