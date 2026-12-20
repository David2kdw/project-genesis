"""Directed replication on uniform offset acquisition. G-audit."""
from .assembly_check import CASES, validate
from .common import table

if __name__=="__main__":
    table("results/assembly/repeat.csv",
          validate(CASES[-1:],16384,131072,base=33800301,seed=4800753))
