from pathlib import Path
import argparse

def arguments(extra=False):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--results', required=True, type=Path, help='Directory containing completed analysis results')
    p.add_argument('--output', required=True, type=Path, help='New, non-existing output directory')
    if extra:
        p.add_argument('--analysis', required=True, type=Path, help='Supplementary computation output directory')
    a=p.parse_args()
    a.results=a.results.resolve(strict=True)
    if extra: a.analysis=a.analysis.resolve(strict=True)
    a.output=a.output.resolve()
    a.output.mkdir(parents=True,exist_ok=False)
    return a
