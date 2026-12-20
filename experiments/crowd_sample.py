"""Only the G4 new trials. G2's collision cells are read separately."""
import argparse

from .assembly_sample import sample
from .crowd_panel import design,HISTORY,OUT


def run(workers):
    cfg,cells = design()
    sample(workers,cfg,[c for c in cells if c.case!=HISTORY],OUT,"G4 independent routing")


if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--workers",type=int,default=1)
    run(parser.parse_args().workers)
