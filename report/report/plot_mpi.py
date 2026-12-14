"""python plot_mpi.py [mpi-results.log] [--output DIR] — нужны numpy и matplotlib."""
from pathlib import Path
import argparse, csv, re
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

def read_log(path):
    text = path.read_text(encoding="utf-8-sig")
    pattern = (r'N(\d+)_([TP])(\d+)\.log:\s+N=\1 (threads|processes)=\3\s+'
               r'iterations=(\d+) eps=(\S+)\s+S=(\S+)\s+time=(\S+) s\s+exit_code=0\b')
    data = {}
    for n, mode, count, kind, it, eps, check, t in re.findall(pattern, text):
        assert (mode, kind) in [('T','threads'),('P','processes')]
        key = int(n), int(count) if mode=='P' else 0
        assert key not in data and float(t)>0
        data[key] = dict(version='mpi' if mode=='P' else 'seq',N=int(n),
                         p=count if mode=='P' else '', threads=count if mode=='T' else '',
                         time_s=t, iterations=it, eps=eps, checksum=check, exit_code=0)
    assert len(data)==text.count('exit_code=')==text.count('.log:')
    for (n,p), row in data.items():
        t=float(row['time_s'])
        assert row['checksum']==data[n,0]['checksum']
        s=float(data[n,1]['time_s'])/t if p else ''
        row.update(speedup=s,efficiency=s/p if p else '',speedup_vs_seq=float(data[n,0]['time_s'])/t)
    return data

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('log',type=Path,nargs='?',default=Path('mpi-results.log'))
    parser.add_argument('--output',type=Path,default=Path('.'))
    args=parser.parse_args()
    out=args.output
    out.mkdir(exist_ok=True,parents=True)
    data=read_log(args.log)
    with (out/'mpi-results.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f, fieldnames=list(next(iter(data.values()))))
        writer.writeheader()
        writer.writerows(data.values())
    ns=sorted({n for n,p in data})
    ps=sorted({p for n,p in data if p})
    plt.rcParams.update({'font.size':11,'pdf.fonttype':42})
    fig=plt.figure(figsize=(10,6.4))
    fig.subplots_adjust(left=.03,right=.85,bottom=.08,top=.88)
    ax=fig.add_subplot(111,projection='3d')
    times={(n,p):float(row['time_s']) for (n,p),row in data.items() if p}
    for p in ps:
        grids=[n for n in ns if (n,p) in times]
        ax.plot([np.log2(p)]*len(grids),grids,[times[n,p] for n in grids],
                color='#84919e',alpha=.35,linewidth=.7)
    for n,c in zip(ns,['#236c9f','#149184','#cc8733','#8c4e91']):
        ax.plot(np.log2(ps),[n]*len(ps),[times.get((n,p),np.nan) for p in ps],
                '-o',color=c,linewidth=2.3,markersize=4.5,label=f'N={n}')
    ticks=[1,2,4,6,10,20,40,60,100,160]
    ax.set_xticks(np.log2(ticks),labels=ticks)
    ax.set_yticks(ns)
    ax.tick_params(axis="x",labelsize=9.5)
    ax.set_xlabel('p, процессы (шкала log₂)',labelpad=12)
    ax.set_ylabel('Размер сетки N',labelpad=12)
    ax.text2D(1.10,.52,'Время T, с',rotation=90,va='center',transform=ax.transAxes)
    ax.set_zlim(0,20*np.ceil(max(times.values())/20))
    ax.view_init(elev=25,azim=-58)
    ax.set_box_aspect((1.3,1.15,.85))
    ax.legend(loc='upper left',bbox_to_anchor=(0,.98),frameon=False)
    for ext in ['pdf','png']:
        fig.savefig(out/f'mpi_3d-mpi.{ext}',dpi=210,bbox_inches='tight',pad_inches=.2)
    plt.close(fig)
if __name__=='__main__':
    main()
