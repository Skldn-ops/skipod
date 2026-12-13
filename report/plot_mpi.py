#!/usr/bin/env python3
"""python3 plot_mpi.py [--input input_mpi.zip] [--output .]
Uses the single MPI_MAX solve-time result in each log, not scheduler runtime.
No repeat samples or rank identifiers are invented.
"""
import argparse,csv,re,zipfile,json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

def main():
 ap=argparse.ArgumentParser(description=__doc__)
 ap.add_argument('--input',type=Path,default=Path(__file__).resolve().parent/'input_mpi.zip')
 ap.add_argument('--output',type=Path,default=Path(__file__).resolve().parent)
 a=ap.parse_args();a.output.mkdir(parents=True,exist_ok=True)
 rows=[]
 with zipfile.ZipFile(a.input) as z:
  for name in z.namelist():
   m=re.search(r'(\d+)N-(\d+)p-mpi\.txt$',name)
   if not m:continue
   n,p=map(int,m.groups());s=z.read(name).decode('utf-8-sig')
   times=re.findall(r'\btime=([\d.eE+-]+)\s+s',s)
   assert len(times)==1,name
   assert int(re.search(r'^#BSUB\s+-n\s+(\d+)',s,re.M)[1])==p,name
   checks=re.findall(r'^S=(\S+)',s,re.M);iters=re.findall(r'iterations=(\d+)',s)
   assert len(checks)==len(iters)==1,name
   rows.append(dict(N=n,p=p,time_s=float(times[0]),iterations=int(iters[0]),eps=float(re.search(r'eps=([\d.eE+-]+)',s)[1]),S=checks[0],command=next(l for l in s.splitlines() if 'mpiexec' in l)))
 rows.sort(key=lambda r:(r['N'],r['p']))
 ns=sorted({r['N'] for r in rows});ps=sorted({r['p'] for r in rows})
 times={(r['N'],r['p']):r['time_s'] for r in rows}
 assert len(times)==len(rows)==len(ns)*len(ps)
 for n in ns:
  assert len({r['S'] for r in rows if r['N']==n})==1
  assert len({r['iterations'] for r in rows if r['N']==n})==1
 for r in rows:
  r['speedup']=times[r['N'],1]/r['time_s'];r['efficiency']=r['speedup']/r['p']
 with (a.output/'results.csv').open('w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
 plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False})
 colors=['#236c9f','#149184','#cc8733','#8c4e91']
 fig=plt.figure(figsize=(10,6.4));fig.subplots_adjust(left=.03,right=.85,bottom=.08,top=.88)
 ax=fig.add_subplot(111,projection='3d');x=np.log2(ps)
 for n,c in zip(ns,colors):ax.plot(x,[n]*len(ps),[times[n,p] for p in ps],'-o',color=c,linewidth=2.3,markersize=5,label=f'N={n}')
 for j,p in enumerate(ps):ax.plot([x[j]]*len(ns),ns,[times[n,p] for n in ns],color='#84919e',alpha=.35,linewidth=.7)
 ax.set_xticks(x,labels=ps);ax.set_yticks(ns)
 ax.set_xlabel('p, процессы (шкала log₂)',labelpad=12);ax.set_ylabel('Размер сетки N',labelpad=12)
 ax.text2D(1.10,.52,'Время T, с',rotation=90,va='center',transform=ax.transAxes)
 ax.set_zlim(0,55);ax.view_init(elev=25,azim=-58);ax.set_box_aspect((1.3,1.15,.85))
 ax.legend(loc='upper left',bbox_to_anchor=(0,.98),frameon=False)
 ax.set_title('Масштабируемость MPI: время решения T(N, p)\nДанные mpi-old.zip; один итоговый результат на конфигурацию',pad=16)
 fig.savefig(a.output/'mpi_3d.png',dpi=210,bbox_inches='tight');fig.savefig(a.output/'mpi_3d.pdf',bbox_inches='tight');plt.close(fig)
 fig,axs=plt.subplots(1,2,figsize=(11,4.5),layout='constrained')
 for n,c in zip(ns,colors):
  y=[times[n,1]/times[n,p] for p in ps]
  axs[0].plot(ps,y,'o-',color=c,label=f'N={n}');axs[1].plot(ps,[v/p*100 for v,p in zip(y,ps)],'o-',color=c,label=f'N={n}')
 axs[0].plot(ps,ps,'--',color='gray',label='Идеал S=p');axs[0].set_ylabel('Ускорение T(1)/T(p)');axs[1].set_ylabel('Эффективность, %')
 for ax in axs:
  ax.set_xscale('log',base=2);ax.set_xticks(ps,labels=ps);ax.set_xlabel('p, процессы');ax.grid(alpha=.2);ax.legend(fontsize=8)
 fig.savefig(a.output/'mpi_speedup.png',dpi=190);plt.close(fig)
 for n in ns:print(n,'T1=',times[n,1],'T32=',times[n,32],'S32=',times[n,1]/times[n,32],'E32=',times[n,1]/times[n,32]/32)
 print('Validated',len(rows),'configurations. p taken from requested resources; no MPI_Comm_size field in logs.')
if __name__=='__main__':main()
