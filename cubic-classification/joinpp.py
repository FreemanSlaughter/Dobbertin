"""Merge the two generated collision lists in the canonical order."""
import sys

def join(jobs, subfiles):
    data = {}
    for path in subfiles:
        with open(path) as f:
            for line in f:
                key = tuple(map(int,line.split(',')[:4]))
                assert key not in data
                data[key] = line
    with open(jobs) as f:
        for job in f:
            print(data.pop(tuple(map(int,job.split()))), end='')
    assert not data

if __name__=='__main__':
    join(sys.argv[1],sys.argv[2:])

