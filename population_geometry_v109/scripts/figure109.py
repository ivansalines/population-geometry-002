"""Replot the exploratory stride-6 case from either run directory."""
import sys
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np,pandas as pd
def plot(o):
 def get(k):
  return pd.read_csv(o/(k+'.csv')).query("route=='main' and contrast=='half' and stride==6")
 g=get('targets');t=get('weight_path');s=get('summary').iloc[0]
 teal='#007f79';orange='#cc562f';ink='#143654';grey='#486478'
 plt.rcParams.update({'text.color':ink,'axes.labelcolor':ink,'xtick.color':grey,'ytick.color':grey,'font.size':10,'font.family':'DejaVu Sans'})
 fig=plt.figure(figsize=(12,6.3))
 fig.text(.055,.923,'POPULATION GEOMETRY    /    109      •      CUBIC INTERPOLATION      /      STRIDE 6      /      HALF STEP',color=teal,weight='bold',size=11)
 fig.text(.055,.821,'How slope weighting changes alignment',size=25,fontfamily='DejaVu Serif')
 fig.text(.055,.751,'Shift the sampling grid for D alone, then for the other five banks. Compare their responses across 15 targets.',size=12,color=grey)
 ax=fig.add_axes([.075,.23,.36,.41]);bx=fig.add_axes([.52,.23,.45,.41])
 for a in [ax,bx]:
  a.spines[:].set_visible(False);a.grid(axis='y',color='#d9e5e9',lw=.8);a.set_axisbelow(True);a.tick_params(length=0,pad=5)
 ax.axhline(0,color=ink,lw=1)
 ax.plot(t.power,t.cosine,color=teal,lw=2.8)
 ax.scatter([0,1],[s.cos_fixed,s.cos_linear],s=45,color=teal,zorder=4)
 ax.scatter([1],[s.cos_shift],s=120,edgecolor=orange,lw=2,facecolor='none',zorder=5)
 if s.first_power>=0:
  ax.axvline(s.first_power,color=grey,lw=1,ls='--')
  ax.text(s.first_power,.93,' p ≈ %.4f'%s.first_power,ha='center',va='center',backgroundcolor='white')
 ax.set(xlim=(-.035,1.04),ylim=(-1.08,1.08),xlabel='Weight exponent p',ylabel='Cosine')
 ax.set_title('Alignment as the weighting increases',loc='left',size=13,pad=14,weight='bold')
 x=np.arange(len(g))
 bx.bar(x-.19,100*g.fixed_share,.38,color=teal,label='Fixed residual')
 bx.bar(x+.19,100*g.shift_share,.38,color=orange,label='Measured shift')
 bx.set_xticks(x,g.pair);bx.set_ylim(0,100);bx.set_xlim(-.7,len(g)-.3);bx.set_ylabel('Absolute product share (%)')
 bx.set_title('Where the dot product is concentrated',loc='left',size=13,pad=14,weight='bold')
 bx.legend(loc='upper left',ncol=2,frameon=False)
 fig.text(.055,.075,f'Residual    {s.cos_fixed:+.5f}          Linear prediction    {s.cos_linear:+.5f}          Measured    {s.cos_shift:+.5f}          Measured without DE    {s.cos_shift_no_DE:+.5f}',size=11,weight='bold')
 fig.text(.055,.025,'The exponent changes the metric only. The orange ring marks the measured cosine at the full inverse-slope prediction.',size=10,color=grey)
 fig.savefig(o/'population_geometry_v109_amplification.png',dpi=165)
 plt.close(fig)
if __name__=='__main__':plot(Path(sys.argv[1]))
