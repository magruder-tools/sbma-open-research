"""Original chart from public aggregate summaries."""
import matplotlib
matplotlib.use("Agg")
matplotlib.rcParams["svg.hashsalt"]="sbmaT18"
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
from contrast import R,A,B,means,BASE
plt.rcParams.update({"font.size":11,"font.family":"DejaVu Sans","axes.spines.top":False,
 "axes.spines.right":False,"axes.spines.left":False,"axes.spines.bottom":False,
 "xtick.major.size":0,"ytick.major.size":0})
navy="#162E46";teal="#007163";orange="#B04F18";muted="#465D73"
fig,axes=plt.subplots(1,2,figsize=(11.7,5.35),dpi=155,sharey=True)
fig.subplots_adjust(left=.095,right=.977,bottom=.255,top=.685,wspace=.12)
fig.text(.039,.917,"Placebo testosterone fell at visits without planned inpatient tests",
         fontsize=16.4,fontweight="bold",color=navy)
fig.text(.04,.854,"JASMITT   /   Mean change in serum testosterone from baseline, ng/mL",
         fontsize=11.5,color=muted)
for ax,s,name in zip(axes,[A,B],["06DB    ·    98–99 measured","11DB    ·    42 measured"]):
 ax.set_title(name,loc='left',color=navy,pad=10,fontsize=12,fontweight="bold")
 ax.set_xlim(-4,52);ax.set_ylim(-2.24,.60);ax.set_yticks([-2,-1.5,-1,-.5,0,.5])
 ax.set_xticks(list(range(0,49,12)));ax.tick_params(colors=muted,pad=7)
 ax.axhline(0,color="#96AABD",zorder=1,lw=1.1)
 for y in [-2,-1.5,-1,-.5,.5]:ax.axhline(y,color="#DFE5EA",zorder=0,lw=.7)
 ax.set_xlabel("Study week",color=muted,labelpad=7)
 for trial,w,n,y,d,l,h,f in means():
  if trial!=s:continue
  admit=R[s,w]['admission_ck']
  color,mark=(teal,"o") if admit else (orange,"D")
  ax.errorbar(w,d,yerr=h-d,color=color,marker=mark,capsize=4,capthick=1.6,
              elinewidth=1.6,markersize=7.5,zorder=3)
  if w:ax.annotate(f"{d:+.2f}".replace("-","−"),(w,h),xytext=(0,4),textcoords='offset points',ha='center',color=color,fontweight='bold',fontsize=10)
 if s==B:
  for w in (12,36):
   ax.text(w,-.55,"Hormone\nunreported",fontsize=9,ha='center',va='top',color="#697E92")
handles=[Line2D([0],[0],ls='',color=c,marker=k,markersize=7.5,label=l)
         for c,k,l in [(teal,"o","Inpatient tests planned"),(orange,"D","No inpatient tests planned")]]
fig.legend(handles=handles,ncol=2,loc="lower left",bbox_to_anchor=(.028,.069),frameon=False,
           handletextpad=.3,columnspacing=1.6,labelcolor=navy,fontsize=10.8)
fig.text(.04,.036,"Whiskers show nominal 95% intervals. Eligibility defined the visit schedule. Actual draw setting and time are unknown.",
        fontsize=9.6,color=muted)
fig.savefig(BASE/"placebo.svg",facecolor="white",metadata={"Date": None})
