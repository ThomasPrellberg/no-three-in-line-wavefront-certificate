"""Draw the two fixed schedules and the restriction of the second to 75 groups."""
from pathlib import Path
import json

def panel(name, label):
    data = json.loads(Path(name+'.json').read_text())
    gone = set(data.get('zero', []))
    lines = [r'\begin{tikzpicture}[x=.174cm,y=.174cm]',
             r'\node[ink,font=\small\sffamily] at (11.5,24.6) {'+label+'};']
    for k, ((i,j,a,b,_), o) in enumerate(zip(data['groups'],data['orientation'])):
        x,y = 32*i+a-2897, 32*j+b-2897
        for u,v,t in [(x,y,o)] + ([(y,x,o^2)] if x!=y else []):
            shade = 'gold!13!white' if k in gone else f'ink!{round(100*k/106)}!mist'
            lines.append(fr'\fill[{shade}] ({u+.028},{v+.028}) rectangle ({u+.972},{v+.972});')
            if k in gone:
                lines.append(fr'\draw[gold,line width=.46pt] ({u+.22},{v+.22})--({u+.78},{v+.78}) ({u+.22},{v+.78})--({u+.78},{v+.22});')
                continue
            X,Y = u+.5,v+.5
            dx,dy = [(-1,0),(1,0),(0,-1),(0,1)][t]
            lines.append(fr'\draw[{"white" if k>50 else "ink"},line width=.34pt,line cap=round] ({X-.31*dx},{Y-.31*dy}) -- ({X+.31*dx},{Y+.31*dy}) -- ({X+.08*dx-.18*dy},{Y+.08*dy+.18*dx}) ({X+.31*dx},{Y+.31*dy}) -- ({X+.08*dx+.18*dy},{Y+.08*dy-.18*dx});')
    lines.append(r'\end{tikzpicture}')
    return '\n'.join(lines)

Path('maps.tex').write_text('\n\\hfil\n'.join([
    panel('signed8',r'\textbf{A, B}\quad Original order'),
    panel('win',r'\textbf{C}\quad New order'),
    panel('trim',r'\textbf{D}\quad After deletion')])+'\n')
