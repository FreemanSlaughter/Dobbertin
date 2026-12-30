"""Classify prime degrees from1447 with one explicit signed exception."""
from pathlib import Path

ROOT = Path(__file__).resolve().parent
import csv,json
import cover_check
import scalar_product
import certify
import certify_exp
import certify_merged

if not __debug__:raise SystemExit('Enable assertions.')

def main():
 missing=cover_check.cover()
 assert len(missing)==1721
 with (ROOT / 'scalar1447.csv').open() as f:
  rows=list(csv.reader(f));assert rows.pop(0)==['p','a','b','c','sign','e','q_numerator','q_denominator']
 assert len(rows)==1708
 found=set()
 for i,row in enumerate(rows):
  key=tuple(map(int,row[:5]));assert key not in found
  scalar_product.verify(row);found.add(key)
  if i%200==199:print('Scalar comparisons',i+1,flush=True)
 extras=json.loads((ROOT / 'band_extra.json').read_text())
 assert len(extras)==12
 for record in extras:
  row=record['certificate'];key=tuple(row['key'][:5]);assert key not in found
  fn={'groups':certify.verify,'phase':certify_exp.verify,'merged':certify_merged.verify}[record['kind']]
  print(record['kind'],key,'saved',fn(row),flush=True)
  found.add(key)
 assert missing-found=={(1459,135,606,955,-1)}
 assert len(missing&found)==1720
 print('Exactly one signed prime support remains:',missing-found,flush=True)

if __name__=='__main__':main()
