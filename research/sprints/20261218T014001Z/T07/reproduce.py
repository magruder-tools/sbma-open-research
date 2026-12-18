"""Run as python3 reproduce.py [--workbook local_copy.xlsx] [--only T12]."""
import argparse

from common import load
from alignment import t13
from gait import t07,t12
from forecast import t15

if __name__=='__main__':
    analyses={'T07':t07,'T12':t12,'T13':t13,'T15':t15}
    p=argparse.ArgumentParser()
    p.add_argument('--workbook',help='Optional local copy, verified by SHA-256')
    p.add_argument('--only',choices=analyses)
    args=p.parse_args()
    data=load(args.workbook)
    for key,fn in analyses.items():
        if args.only in (None,key):
            fn(data)
