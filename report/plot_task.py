"""Usage: python3 plot_task.py [input.zip]. Requires numpy, matplotlib.
Preserves supplied times; five-repeat averages are declared by the data author.
"""
from pathlib import Path
import sys, re, zipfile, csv
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
out = Path(__file__).resolve().parent
archive = Path(sys.argv[1]) if len(sys.argv)>1 else out/'input.zip'
rows=[]
with zipfile.ZipFile(archive) as z:
    for name in z.namelist():
        m=re.search(r'(\d+)N-(\d+)t-task\.txt$', name)
        if not m: continue
        n,t=map(int,m.groups()); s=z.read(name).decode(errors='replace')
        assert int(re.search(r'OMP_NUM_THREADS=(\d+)',s)[1])==t
        times=re.findall(r'^time=([\d.eE+-]+) s',s,re.M)
        assert len(times)==1, (name,times)
        it,eps=re.search(r'iterations=(\d+) eps=([\d.eE+-]+)',s).groups()
        checksum=re.search(r'^S=([\d.eE+-]+)',s,re.M)[1]
        rows.append(dict(N=n,threads=t,time_s=float(times[0]),iterations=int(it),eps=eps,checksum=checksum))
rows.sort(key=lambda r:(r['N'],r['threads']))
ns=sorted({r['N'] for r in rows}); ts=sorted({r['threads'] for r in rows})
assert len(rows)==len(ns)*len(ts)==len({(r['N'],r['threads']) for r in rows})
for n in ns:
    subset=[r for r in rows if r['N']==n]
    assert len({(r['iterations'],r['eps'],r['checksum']) for r in subset})==1
    base=next(r['time_s'] for r in subset if r['threads']==1)
    for r in subset:
        r['speedup']=base/r['time_s']; r['efficiency']=r['speedup']/r['threads']
with (out/'results.csv').open('w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'pdf.fonttype':42})
colors=['#617184','#167f88','#c47825','#7752a5']
fig=plt.figure(figsize=(10,6.4));fig.subplots_adjust(left=.01,right=.85,bottom=.05,top=.96)
ax=fig.add_subplot(111,projection='3d')
for n,c in zip(ns,colors):
    y=[r['time_s'] for r in rows if r['N']==n]
    ax.plot(ts,[n]*len(ts),y,'-o',color=c,lw=2.2,ms=5,label=f'N = {n}')
ax.set_xticks(ts);ax.set_yticks(ns);ax.set_zlim(0,150)
ax.set_xlabel('Число потоков t',labelpad=10);ax.set_ylabel('Размер сетки N',labelpad=12)
ax.text2D(1.08,.50,'Время T, с',rotation=90,va='center',transform=ax.transAxes)
ax.view_init(elev=25,azim=-58);ax.set_box_aspect((1.3,1.15,.85))
ax.legend(loc='upper left',bbox_to_anchor=(0,.96),frameon=False)
for ext in ['pdf','png']:fig.savefig(out/f'task_3d.{ext}',dpi=220,bbox_inches='tight')
plt.close(fig)
fig,axes=plt.subplots(1,2,figsize=(10,4.2),layout='constrained')
for n,c in zip(ns,colors):
    rs=[r for r in rows if r['N']==n]
    axes[0].plot(ts,[r['time_s'] for r in rs],'-o',color=c,label=f'N={n}')
    axes[1].plot(ts,[r['speedup'] for r in rs],'-o',color=c,label=f'N={n}')
axes[0].set_yscale('log');axes[0].set_ylabel('Время T, с (логарифмическая шкала)')
axes[1].plot(ts,ts,'--',color='gray',label='Линейное ускорение');axes[1].set_ylabel('Ускорение T(1)/T(t)')
for ax in axes:ax.set_xlabel('Число потоков t');ax.set_xticks(ts);ax.grid(alpha=.25);ax.legend(fontsize=8)
for ext in ['pdf','png']:fig.savefig(out/f'task_details.{ext}',dpi=220)
for n in ns:
    rs=[r for r in rows if r['N']==n];best=min(rs,key=lambda r:r['time_s']);last=rs[-1]
    print(n,'best:',best['threads'],best['speedup'],'t8:',last['speedup'], 'eff8:',last['efficiency'])
