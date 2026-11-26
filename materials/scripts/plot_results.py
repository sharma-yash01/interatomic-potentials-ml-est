#!/usr/bin/env python3
"""Regenerate the presentation figures from the committed baseline CSV tables."""
from pathlib import Path
import csv
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
ROOT=Path(__file__).resolve().parents[1]
COLORS=['#777777','#28678a'];HATCHES=['','///'];LABELS=['Scratch','Fine tuned']
def read(name):
    with (ROOT/'results'/name).open() as f:return list(csv.DictReader(f))
def style(ax):
    ax.spines[['top','right']].set_visible(False);ax.set_axisbelow(True);ax.grid(axis='y',alpha=.15)
def save(fig,name):
    folder=ROOT/'results/figures';folder.mkdir(parents=True,exist_ok=True)
    for ext in ['png','svg']:fig.savefig(folder/(name+'.'+ext),dpi=180,facecolor='white')
    for p in folder.glob(name+'.svg'):
        p.write_text(chr(10).join(line.rstrip() for line in p.read_text().splitlines())+chr(10))
    plt.close(fig)
def main():
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'axes.titlesize':12,'axes.labelsize':11,'svg.fonttype':'none'})
    data={x['route']:x for x in read('prediction-summary.csv')};routes=['scratch','fine_tuning']
    fig,axes=plt.subplots(1,3,figsize=(12,4.6));fig.subplots_adjust(left=.075,right=.985,bottom=.22,top=.74,wspace=.4)
    fig.suptitle('Baseline fine tuning lowers energy and stress errors',y=.97,fontsize=16)
    fig.text(.5,.86,'Same 2,557-configuration benchmark · one saved model per route',ha='center',fontsize=11,color='#444444')
    for ax,(key,title,ylabel,fmt) in zip(axes,[('energy_RMSE_meV_atom','Energy','RMSE (meV/atom)','.3f'),('force_RMSE_eV_A','Forces','RMSE (eV/Å)','.4f'),('stress_RMSE_meV_A3','Stress','RMSE (meV/Å³)','.3f')]):
        values=[float(data[r][key]) for r in routes]
        for i,value in enumerate(values):
            ax.bar(i,value,width=.6,color=COLORS[i],hatch=HATCHES[i],edgecolor='white');ax.text(i,value+max(values)*.04,format(value,fmt),ha='center',fontsize=11)
        ax.set_xticks([0,1],LABELS);ax.set_ylim(0,max(values)*1.2);ax.set_title(title);ax.set_ylabel(ylabel);style(ax)
    save(fig,'baseline-prediction-errors')
    rows=read('prediction-by-group.csv');mapping={(x['route'],x['configuration_group']):x for x in rows}
    groups=[p+'/'+s for p in ['2H','3C','4H','6H','8H','9R'] for s in ['crystalline','disordered']]
    fig,ax=plt.subplots(figsize=(11,7.3));fig.subplots_adjust(left=.31,right=.97,bottom=.13,top=.85)
    ys=np.arange(len(groups))
    for i,r in enumerate(routes):
        values=[float(mapping[r,g]['force_RMSE_eV_A']) for g in groups];y=ys+(i-.5)*.35
        bars=ax.barh(y,values,height=.32,color=COLORS[i],hatch=HATCHES[i],edgecolor='white',label=LABELS[i])
        for b,value in zip(bars,values):ax.text(value+.0025,b.get_y()+b.get_height()/2,f'{value:.3f}',va='center',fontsize=9)
    ax.set_yticks(ys,[g.replace('/',' · ')+f"  (n={mapping['scratch',g]['configurations']})" for g in groups],fontsize=10)
    ax.invert_yaxis();ax.set_xlim(0,.245);ax.set_xlabel('Force-component RMSE (eV/Å)');ax.spines[['top','right']].set_visible(False);ax.grid(axis='x',alpha=.15);ax.set_axisbelow(True)
    fig.suptitle('Force errors vary strongly across configuration groups',fontsize=15,y=.97)
    fig.text(.5,.91,'Fixed benchmark · subgroup sizes shown beside labels',ha='center',fontsize=11,color='#444444')
    fig.legend(handles=[Patch(facecolor=COLORS[i],hatch=HATCHES[i],label=LABELS[i],edgecolor='white') for i in range(2)],loc='lower center',ncol=2,frameon=False)
    save(fig,'force-errors-by-group')
    print('Regenerated both figures as PNG and SVG.')
if __name__=='__main__':main()
