"""Plot the verified HLA benchmark with the MHC article's visual conventions."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.ticker import LogLocator,LogFormatterMathtext
import numpy as np
TOOLS=['DipGenie-v2','cosigt','spechla','t1k','fufihla','hifiasm']
NAMES=['DipGenie v2 + Immuannot','COSIGT + Immuannot','SpecHLA','T1K','FuFiHLA','hifiasm + Immuannot']
COLORS=['#0072B2','#E69F00','#CC79A7','#D55E00','#009E73','#454545']
DEPTHS=['2x','4x','8x','16x','32x','Total']

def plot(data,output):
 output=Path(output);output.mkdir(parents=True,exist_ok=True)
 rows={(r['tool'],r['depth']):r for r in data['rows']}
 plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'svg.fonttype':'none','axes.spines.top':False,'axes.spines.right':False})
 def draw(stem,panels,tools):
  fig,axes=plt.subplots(1,2,figsize=(16,6.5));width=.8/len(tools)
  for ax,(title,metric,den,log) in zip(axes,panels):
   for i,t in enumerate(tools):
    ti=TOOLS.index(t);xs=np.arange(6)+(i-(len(tools)-1)/2)*width
    for x,d in zip(xs,DEPTHS):
     r=rows[t,d]
     if r['status']=='FAILED':
      ax.text(x,.018,'Failed',rotation=90,ha='center',va='bottom',color=COLORS[ti],fontsize=8,transform=ax.get_xaxis_transform());continue
     value=metric(r);height=value if log else 100*value/den
     bar=ax.bar(x,height,width*.92,color=COLORS[ti],edgecolor='white',linewidth=.4)
     if r['status']=='NO_DIPLOID_OUTPUT':bar[0].set_hatch('///')
     label=f'{value:.1f}' if log else f'{value}/{den}'
     ax.annotate(label,(x,height),xytext=(0,3),textcoords='offset points',ha='center',va='bottom',rotation=90,fontsize=8)
   ax.set_title(title,fontweight='bold',pad=14);ax.set_xticks(np.arange(6),['2×','4×','8×','16×','32×','Total']);ax.set_xlabel('Read depth')
   ax.grid(axis='y',alpha=.18);ax.set_axisbelow(True)
   if log:
    ax.set_yscale('log');ax.yaxis.set_major_locator(LogLocator(base=10));ax.yaxis.set_major_formatter(LogFormatterMathtext());ax.margins(y=.45)
   else:ax.set_ylim(0,122);ax.set_yticks([0,20,40,60,80,100]);ax.set_ylabel('Accuracy (%)' if stem=='hla_typing' else 'Exact recovery (%)')
  handles=[Patch(facecolor=COLORS[TOOLS.index(t)],label=NAMES[TOOLS.index(t)]) for t in tools]
  fig.legend(handles=handles,loc='upper center',ncol=3,frameon=False,bbox_to_anchor=(.5,1.0))
  short_methods='DipGenie v2, COSIGT, SpecHLA and T1K' if 't1k' in tools else 'DipGenie v2, COSIGT and SpecHLA'
  fig.text(.5,.015,f'{short_methods}: Illumina. FuFiHLA and hifiasm: HiFi. No Hi-C. Total is not matched read depth.',ha='center',fontsize=10)
  fig.tight_layout(rect=(0,.055,1,.86))
  for ext in ['png','svg']:fig.savefig(output/f'{stem}.{ext}',dpi=180,bbox_inches='tight')
  plt.close(fig)
 draw('hla_typing',[(f'{n}-field allele typing',lambda r,n=n:r['typing'][str(n)]['correct'],12,False) for n in [2,3]],TOOLS)
 draw('hla_recovery',[('Exact gene copies',lambda r:r['exact']['correct'],12,False),('Genes with both copies exact',lambda r:r['exact']['both_copies'],6,False)],[t for t in TOOLS if t!='t1k'])
 draw('hla_runtime',[('Elapsed time (seconds)',lambda r:r['total_resources']['seconds'],None,True),('Peak RSS (GiB)',lambda r:r['total_resources']['max_rss_kib']/1048576,None,True)],TOOLS)
