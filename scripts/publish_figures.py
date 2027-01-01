"""One command to draw the retained plates, panels and sources with table-only dependencies."""
from artwork import *
import runpy
if __name__=='__main__':
    for p in (base/'main',base/'supplementary',base/'panels',src):
        p.mkdir(exist_ok=True,parents=True)
    history()
    chronology()
    runpy.run_path('scripts/figures.py',run_name='__main__')
    runpy.run_path('scripts/extra_plates.py',run_name='__main__')
