from pathlib import Path
import hashlib,sys
R=Path(__file__).resolve().parents[1]
for n in ['bank_matrices.csv','gram_matrices.csv']:
 raw=(Path(sys.argv[1])/n).read_bytes()
 assert hashlib.sha256(raw).hexdigest()+'  '+n in (R/'parent/PARENT_V84_OUTPUT_SHA256.txt').read_text()
 lines=raw.splitlines(True)
 with (R/'inputs'/n).open('wb') as f:
  f.write(lines[0])
  for line in lines[1:]:
   x=line.decode().split(',')
   if x[:4]==['1269','base','frozen_trace','reference'] and x[5:7]==['regular_orthogonal_odd','14.0'] and (n.startswith('bank') or x[7:9]==['1','whole']):f.write(line)
