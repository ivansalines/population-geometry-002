"""Reverse-grid fixture exercises the full scoring branch without a v107 solve."""
from inspect_population_geometry_v107 import *
from report107 import export
from tempfile import TemporaryDirectory
import subprocess
def run():
    old,ref=data();fr=read('frozen_v106',ROOT)
    d=analyze(ref,old,fr,False);d['prospective']=forward(fr,d['transfer'])
    for route in ROUTES:
        g=d['transfer'].query('route==@route')
        need(max(abs(g.new-times(route,105)))<2e-8,'reverse replay')
    with TemporaryDirectory() as path:
        root=Path(path);export(root,d,dict(preflight=False))
        subprocess.run(['node',str(ROOT/'scripts/check_board.js'),str(root/'population_geometry_v107_conditioning.html')],check=True)
    print('Reverse-grid fixture PASS. Temporary figures discarded.')
if __name__=='__main__':run()
