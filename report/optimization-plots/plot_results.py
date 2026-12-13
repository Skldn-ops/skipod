from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import csv
OUT=Path(__file__).resolve().parent
LABELS=['-O0','-O2','-O3','-Ofast']
DATA={
 'seq':[.084373237,.058066278,.058087191,.055527456],
 'for':[.082768349,.056217808,.055494071,.051502265],
 'task':[.097478790,.056527115,.066343023,.060843266],
 'MPI':[.064693293,.060166868,.022896845,.026240523],
}
COLORS=['#516579','#167c80','#b66722','#7854a4']
plt.rcParams.update({'font.size':11,'axes.spines.top':False,'axes.spines.right':False})
fig,ax=plt.subplots(figsize=(10,3.6),constrained_layout=True)
for (m,y),c in zip(DATA.items(),COLORS):ax.plot(LABELS,y,'o-',label=m,color=c)
ax.set(ylabel='Усредненное время решения, с',xlabel='Опция компилятора',title='Сравнение реализаций')
ax.grid(alpha=.2);ax.legend(ncol=4)
fig.savefig(OUT/'execution_times.png',dpi=190);plt.close(fig)
fig,ax=plt.subplots(figsize=(10,3.6),constrained_layout=True)
for m,c in zip(['for','task','MPI'],COLORS[1:]):
 y=[a/b for a,b in zip(DATA['seq'],DATA[m])]
 ax.plot(LABELS,y,'o-',label=m,color=c)
 for i,v in enumerate(y):
  if m != 'MPI': continue
  ax.annotate(f'{v:.3f}',(i,v),xytext=(0,9 if m!='task' else -15),textcoords='offset points',ha='center',fontsize=9)
ax.axhline(1,color='gray',linestyle='--')
ax.set(ylabel='T(seq) / T(версия)',xlabel='Опция компилятора',ylim=(.65,2.85),title='Относительная производительность')
ax.grid(alpha=.2);ax.legend(ncol=3)
fig.savefig(OUT/'relative_to_seq.png',dpi=190);plt.close(fig)
fig,axs=plt.subplots(2,2,figsize=(11,8),constrained_layout=True)
for ax,(m,t),c in zip(axs.flat,DATA.items(),COLORS):
 y=[t[0]/v for v in t]
 ax.plot(LABELS,y,'o-',color=c)
 for i,v in enumerate(y):ax.annotate(f'{v:.3f}×',(i,v),xytext=(0,9),textcoords='offset points',ha='center')
 ax.axhline(1,color='gray',linestyle='--')
 ax.set(title=m,xlabel='Опция компилятора',ylabel='Ускорение относительно своей -O0',ylim=(0,max(y)*1.2))
 ax.grid(alpha=.2)
fig.suptitle('Влияние оптимизаций: T(-O0) / T(опция)\n',fontsize=14)
fig.savefig(OUT/'optimization_speedup.png',dpi=190);plt.close(fig)
with (OUT/'results.csv').open('w',newline='') as f:
 w=csv.writer(f);w.writerow(['version','option','N','time_s','ratio_to_seq','optimization_speedup'])
 for m,t in DATA.items():
  for i,v in enumerate(t):w.writerow([m,LABELS[i],66,v,DATA['seq'][i]/v,t[0]/v])
if __name__=='__main__':
 for i,o in enumerate(LABELS):print(o,'MPI/seq',DATA['seq'][i]/DATA['MPI'][i],'MPI opt',DATA['MPI'][0]/DATA['MPI'][i])
