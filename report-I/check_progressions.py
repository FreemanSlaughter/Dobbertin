"""Test equally spaced triples in two selected prime dimensions."""
from multiprocessing import Pool
from progression import parity
from pathlib import Path


if __name__=='__main__':
    tasks=[(n,a) for n in [257,509] for a in range(1,(n+1)//2)]
    path=Path(__file__).with_name('progressions.csv')
    data=[tuple(map(int,row.split(','))) for row in path.read_text().splitlines()]
    assert [row[:2] for row in data]==tasks
    with Pool(4) as pool:
        assert all(pool.starmap(parity,data))
    print(f'Checked {len(data)} odd parities')
