"""Publication compositions at 180 mm. Only retained molecular distances and analytic chronology."""
from analysis import *
from matplotlib import pyplot as plt
from matplotlib.patches import Polygon,Rectangle
from matplotlib.font_manager import findfont,FontProperties

from matplotlib.transforms import Bbox
import os,math,sys,re
from PIL import Image
plt.rcParams.update({'font.family':'Liberation Sans','font.size':8,'pdf.fonttype':42,'ps.fonttype':42,'svg.fonttype':'none','svg.hashsalt':'hadean-profiles','text.color':'#202D34','axes.unicode_minus':True})
findfont(FontProperties(family='Liberation Sans'),fallback_to_default=False)
ink='#202D34'
teal='#106D70'
slate='#394E5A'
ochre='#99621C'
grey='#82939B'
pale='#D8E1E3'
wash='#ECF4F3'
dark='#0B5658'
pool='#B8DBD7'
warm='#FAF4E9'
base=Path('figures')
src=base/'source_data'
parts={2:'EF-Tu / EF-G',5:'TyrRS / TrpRS',4:'SRP / receptor',1:'ATP synthase',3:'LeuRS / ValRS'}
simple={2:'EF-Tu / EF-G',5:'Tyr / Trp',4:'SRP / receptor',1:'ATP synthase',3:'Leu / Val'}
suffix=['LG','C10','C20','C40','C60']
def tbl(n):
    return pd.read_table(tables/f'S{n:02}.tsv')
full=tbl(36)
selected=full[full.primary].set_index('part').loc[list(parts)].copy()
selected['label']=list(parts.values())
selected['abbr']=selected.model.str.split('+').str[-1]
panel=tbl(33)
cv=tbl(32)
grid=tbl(13)
inverse=tbl(14)
boot=tbl(35)
sc=tbl(29)
rates=tbl(15)
mark={2:'D',5:'o',4:'s',1:'^',3:'v'}
def paper(h,w=180):
    global fig,ax,W,H
    W,H=w,h
    fig=plt.figure(figsize=(w/25.4,h/25.4),dpi=150)
    ax=fig.add_axes([0,0,1,1],xlim=(0,W),ylim=(H,0))
    ax.set_axis_off()
def label(x,y,s,c=ink,size=8,bold=False,align='left',rotation=0,**kw):
    return ax.text(x,y,s,ha=align,va='center',fontsize=size,color=c,weight='bold' if bold else 'normal',rotation=rotation,zorder=10,**kw)
def rule(x,y,u,v,c=pale,lw=.6,style='-',z=2):
    ax.plot([x,u],[y,v],color=c,lw=lw,ls=style,zorder=z,solid_capstyle='butt')
def connect(x,y,c=teal,lw=1.5,style='-',z=3):
    ax.plot(x,y,color=c,lw=lw,ls=style,zorder=z,solid_capstyle='round',solid_joinstyle='round')
def rect(x,y,w,h,c=wash,z=0):
    ax.add_patch(Rectangle((x,y),w,h,fc=c,ec='none',zorder=z))
def point(x,y,c=teal,m='o',s=4,open=False,z=6):
    ax.plot(x,y,marker=m,markersize=s,color=c,mec=c,mfc='white' if open else c,mew=.95,ls='none',zorder=z)
def heading(ch,x,y,name,size=9.1):
    label(x,y,ch,ink,11,True)
    label(x+7,y,name,ink,size,True)
def span(a,b,l,r,log=False):
    fn=np.log if log else np.asarray
    return lambda x:l+(r-l)*(fn(x)-fn(a))/(fn(b)-fn(a))
def axis(x1,x2,y,x,ticks,unit,fmt=str):
    rule(x1,y,x2,y,grey,.75)
    for t in ticks:
        u=x(t)
        rule(u,y,u,y+1.1,grey,.65)
        label(u,y+3.7,fmt(t),slate,7.25,False,'center')
    if unit:label((x1+x2)/2,y+8.6,unit,ink,8,False,'center')
def segment(x1,x2,y,c,width=.95):
    rule(x1,y,x2,y,c,width)
    for u in [x1,x2]:
        rule(u,y-1.25,u,y+1.25,c,width)
def expand_svg_fonts(path):
    """Avoid CSS font shorthand fallback in librsvg while keeping text editable."""
    def font_css(match):
        weight,size,font=match.groups()
        return f"font-family: {font}, sans-serif; font-weight: {weight or 400}; font-size: {size}px"
    svg=path.read_text()
    svg=re.sub(r"font: (?:(\d+) )?([.0-9]+)px ('[^']+')",font_css,svg)
    if 'font: ' in svg:
        raise ValueError('Unexpected SVG shorthand')
    path.write_text(svg)


def done(n,crops=None):
    fig.canvas.draw()
    rr=fig.canvas.get_renderer()
    boxes=[]
    # Check every visible label, including all five small-multiple axes.
    texts=[t for axes in fig.axes for t in axes.texts]
    for axes in fig.axes[1:]:
        texts.extend(axes.get_xticklabels()+axes.get_yticklabels())
    for a in texts:
        if not a.get_visible() or not a.get_text():continue
        b=a.get_window_extent(rr)
        if b.x0<-.2 or b.x1>fig.bbox.x1+.2 or b.y0<-.2 or b.y1>fig.bbox.y1+.2:
            raise ValueError((n,"outside canvas",a.get_text(),b.bounds))
        for t,q in boxes:
            if b.overlaps(q) and Bbox.intersection(b,q).width>0 and Bbox.intersection(b,q).height>0:
                raise ValueError((n,'overlapping labels',t,a.get_text()))
        boxes.append((a.get_text(),b))
    target=base/('main' if n.isdigit() else 'supplementary')/('Figure'+n)
    for ext in (['pdf','svg','png'] if n.isdigit() else ['pdf','png']):
        fig.savefig(target.with_suffix('.'+ext),dpi=600 if n.isdigit() else 350,facecolor='white',metadata={'Creator':'HADEAN CLOCK'} if ext=='pdf' else None)
    if n.isdigit():
        expand_svg_fonts(target.with_suffix('.svg'))
        with Image.open(target.with_suffix('.png')) as p:
            p.convert('RGB').save(target.with_suffix('.tiff'),compression='tiff_lzw',dpi=(600,600))
    for pid,box in (crops or {}).items():
        x,y,u,v=box
        fig.savefig(base/'panels'/f'{n}{pid.upper()}.pdf',bbox_inches=Bbox.from_extents(x/25.4,(H-v)/25.4,u/25.4,(H-y)/25.4))
    plt.close(fig)
def layer(fig,panel,df):
    save(df,src/f'{fig}{panel}.tsv')

# Family identity follows S20. Markers provide an independent key in greyscale.
colour={2:'#0072B2',5:'#D55E00',4:'#009E73',1:'#CC79A7',3:'#444444'}
# Each pattern repeats within even one model step at journal size.
pattern={2:'-',5:(0,(4,2)),4:(0,(1,1.8)),1:(0,(5,1.8,1.2,1.8)),3:(0,(7,2.3))}
short={2:'EF-Tu / EF-G',5:'TyrRS / TrpRS',4:'SRP / receptor',1:'ATP synthase',3:'LeuRS / ValRS'}
order=selected.sort_values('R',ascending=False)
def family(i,x,y,size=4):
    ax.plot(x,y,marker=mark[i],markersize=size,markeredgecolor=ink,
            markeredgewidth=.48,markerfacecolor=colour[i],ls='none',zorder=7)
def bez(a,b,c,d,col,width):
    from matplotlib.path import Path as Route
    from matplotlib.patches import PathPatch
    path=Route([a,b,c,d],[1,4,4,4])
    ax.add_patch(PathPatch(path,fc='none',ec=col,lw=width,capstyle='round'))
def ancestry():
    heading('a',2,5,'One duplication, two copies at LUCA')
    rule(50,14,50,63,grey,.65,'--')
    label(50,11,'LUCA',ink,8,True,'center')
    label(21,19.6,'Duplication',ink,8,False,'center')
    rule(21,22.5,21,37.5,ochre,.55,':')
    rule(3,40,21,40,slate,1)
    branches=[]
    def branch(x,y,u,v,era,lw):
        branches.append((x,y,u,v,era))
        bez((x,y),(x+(u-x)*.38,y),(x+(u-x)*.45,v),(u,v),ochre if era=='ancestral' else teal,lw)
    for idx,y in enumerate([26,54]):
        branch(21,40,50,y,'ancestral',1.65)
        label(42,y-4.2 if not idx else y+4.2,'Copy '+str(idx+1),ink,7.7,False,'center')
        for sign in [-1,1]:
            t=y+sign*6.4
            branch(50,y,62,t,'subsequent',1.18)
            label(85.5,t,'Bacteria' if sign<0 else 'Archaea',ink,7.6)
            for mul in [-1,1]:
                b=t+mul*2.6
                split=72+(idx+sign*mul)%3*2
                branch(62,t,split,b,'subsequent',.92)
                for k in [-1,1]:
                    tip=b+k*1.25
                    branch(split,b,83,tip,'subsequent',.72)
                    point(83,tip,teal,'o',1.55)
        point(50,y,ink,'o',3.6)
    point(21,40,ochre,'o',4.4)
    label(30.8,29.7,'e₁',ochre,8.5,False,'center',fontfamily='DejaVu Sans')
    label(30.8,50.3,'e₂',ochre,8.5,False,'center',fontfamily='DejaVu Sans')
    # Each tip contributes one path, pooled across copies.
    for y,expr,detail,c in [
        (66.4,'E = e₁ + e₂','Combined ancestral path',ochre),
        (71.6,'P','Mean path from each retained tip to its copy at LUCA',teal),
        (76.8,'R = (E / 2) / P','Mean ancestral / mean subsequent divergence',ink)]:
        label(3,y,expr,c,8.15,True,fontfamily='DejaVu Sans' if y==66.4 else 'Liberation Sans')
        label(26,y,detail,ink,7.9)
    layer('1','A',pd.DataFrame(branches,columns='x0 y0 x1 y1 phase'.split()))


def series(i,x,y,width):
    connect(x,y,colour[i],width,pattern[i])

def history():
    paper(145)
    ancestry()
    heading('b',103,5,'Ancestral divergence by substitution model',8.55)
    mx=np.linspace(119,174,5)
    my=span(5,150,64,13,True)
    label(105.5,38,'Relative ancestral divergence (%)',ink,8,False,'center',90)
    for t in [5,10,20,50,100]:
        y=my(t)
        rule(117,y,177,y,pale,.5)
        label(115.2,y,str(t),slate,7.5,False,'right')
    for x,k in zip(mx,suffix):
        label(x,68,k,ink,7.7,False,'center')
    for i,r in order.iterrows():
        fits=full[full.part==i].set_index('model').loc[['LG']+['LG+'+s for s in suffix[1:]]]
        # Dodge the two nearly coincident pairs within each discrete category.
        xs=mx+{5:-.95,4:.95}.get(i,0)
        yy=my(100*fits.R.to_numpy())
        series(i,xs,yy,1)
        for x,y in zip(xs,yy):
            family(i,x,y,4.05)
    label(146.5,73,'Substitution model',ink,8,False,'center')

    heading('c',2,83,'Ancestral divergence across protein pairs')
    label(176,83,'Conditional 95% intervals',slate,7.9,False,'right')
    fx=span(.32,340,36,175,True)
    for t in [.5,1,2,5,10,20,50,100,200]:
        rule(fx(t),94,fx(t),131,grey if t==100 else pale,.75 if t==100 else .37,'--' if t==100 else '-')
        label(fx(t),134.5,f'{t:g}',slate,7.65,False,'center')
    label(fx(100),91,'Equal divergence',slate,7.5,False,'center')
    for j,(i,r) in enumerate(order.iterrows()):
        y=97+7.75*j
        label(2,y,short[i],ink,8.3)
        segment(fx(100*r.lower),fx(100*r.upper),y,colour[i],1.14)
        family(i,fx(100*r.R),y,4.95)
        label(fx(100*r.upper)+2.25,y,f'{100*r.R:.1f}%',ink,7.9,True)
    rule(36,131,175,131,slate,.6)
    label(105.5,141,'Relative ancestral divergence (%)',ink,8.2,False,'center')
    layer('1','B',full)
    layer('1','C',order.reset_index())
    done('1',dict(a=(0,0,102,80),b=(102,0,180,80),c=(0,79.5,180,145)))


def windows():
    heading('a',2,5,'Time from duplication to LUCA in one scenario')
    earth=int(sc.loc[sc.role=='milestone','ageMa'].iloc[0])
    start,luca,delay=4330,4200,50
    duplication=start-delay
    window=duplication-luca
    x=span(earth,4170,5,174)
    y=22.8
    rule(5,y,175,y,slate,.85)
    ax.annotate('',xy=(176,y),xytext=(171,y),arrowprops=dict(arrowstyle='->',lw=.8,color=slate))
    rule(x(start),y,x(duplication),y,ochre,2)
    rule(x(duplication),y,x(luca),y,teal,2)
    for t,name in [(earth,'Earth forms'),(start,'Illustrative start'),(duplication,'Duplication'),(luca,'LUCA')]:
        u=x(t)
        center=u if t!=earth else 4
        anchor='center' if t!=earth else 'left'
        label(center,12,name,ink,7.9,False,anchor)
        label(center,17,f'{t/1000:.2f} Ga',slate,7.7,False,anchor)
        point(u,y,ink,'o',3.4)
    label((x(start)+x(duplication))/2,28,f'{delay} Myr delay',ochre,7.5,False,'center')
    label((x(duplication)+x(luca))/2,28,f'{window} Myr available',teal,7.6,True,'center')
    layer('2','A',pd.DataFrame([dict(earthMa=earth,originMa=start,delayMyr=delay,duplicationMa=duplication,lucaMa=luca,windowMyr=window)]))

def chronology():
    paper(179)
    windows()
    heading('b',2,38,'Mean ancestral rate relative to the subsequent rate')
    label(177,38,'Duplication at 4.33 Ga',slate,8,False,'right')
    axis_x=span(3500,4300,17,142)
    axis_y=span(.145,300,110,46,True)
    for v in [.2,.5,1,2,5,10,20,50,100,200]:
        y=axis_y(v)
        rule(17,y,142,y,grey if v==1 else pale,.78 if v==1 else .4,'--' if v==1 else '-')
        label(15,y,f'{v:g}×',slate,7.55,False,'right')
    for t in range(3500,4301,100):
        x=axis_x(t)
        rule(x,110,x,111,grey)
        label(x,114,f'{t/1000:.1f}',slate,7.65,False,'center')
    rule(17,110,142,110,slate)
    label(79.5,119,'Assumed LUCA age (Ga)',ink,8,False,'center')
    ages=np.arange(3500,4301)
    factor=ages/(4330-ages)
    # Preserve the propagated bounds in the source table. Only the point fit is drawn.
    curves=[]
    for j,(i,r) in enumerate(order.iterrows()):
        frame=pd.DataFrame(dict(family=r.family,model=r.model,originMa=4330,lucaMa=ages,delayMyr=0,fold=r.R*factor,low=r.lower*factor,high=r.upper*factor))
        curves.append(frame)
        xx=axis_x(ages)
        yy=axis_y(frame.fold)
        series(i,xx,yy,1.25)
        # Monotone smooth leaders retain the endpoint order.
        end=yy.iloc[-1]
        line_y=[50,59,65.1,72,78.1][j]
        bez((142,end),(145,end),(145,line_y),(148,line_y),colour[i],.78)
        family(i,150.2,line_y,4.05)
        label(153,line_y,short[i],ink,7.85)
    layer('2','B',pd.concat(curves))
    landscapes()
    done('2',dict(a=(0,0,180,32),b=(0,33,180,123),c=(0,123,180,179)))


def landscapes():
    from matplotlib.colors import to_hex
    heading('c',2,127,'Joint dependence on duplication and LUCA ages')
    bins=[1,3,10,30,100]
    shades=[to_hex(plt.get_cmap('cividis')(v)) for v in np.linspace(.98,.03,len(bins)+1)]
    hatch='#9BA0A5'
    invalid='#F0F1F2'
    plt.rcParams['hatch.linewidth']=.55
    label(177,127,'Required ancestral-to-subsequent substitution-rate ratio',ink,7.8,False,'right')
    for j,c in enumerate(shades):
        rect(105+12*j,131,12,3.1,c)
        if j:label(105+12*j,137,str(bins[j-1])+'×',slate,7.45,False,'center')
    label(4.5,155,'Duplication age (Ga)',ink,7.8,False,'center',90)
    X,Y=np.meshgrid(np.arange(3500,4301,10),np.arange(4000,4541,10))
    valid=Y>X
    cells=[]
    for j,(i,r) in enumerate(order.iterrows()):
        left=15+33.15*j
        center=left+14
        family(i,center-12,143,4)
        label(center+1.6,143,short[i],ink,7.5,True,'center')
        a=fig.add_axes([left/W,15/H,28/W,17.7/H],facecolor=invalid)
        z=np.full(X.shape,np.nan)
        z[valid]=r.R*X[valid]/(Y[valid]-X[valid])
        a.set(xlim=(3500,4300),ylim=(4000,4540))
        # Vector rate boundaries follow D = L(1 + R/A) exactly.
        a.fill_between([3500,4000,4300],[4000,4000,4300],4540,color=shades[0],lw=0)
        for b,col in zip(bins,shades[1:]):
            x=np.array([3500,4300])
            a.fill_between(x,x,x*(1+r.R/b),color=col,lw=0)
        a.add_patch(Polygon([(4000,4000),(4300,4000),(4300,4300)],fc=invalid,ec=hatch,hatch='////',lw=0))
        a.set_xticks([3500,4300],['3.5','4.3'])
        a.set_yticks([4000,4270,4540],['4.00','4.27','4.54'] if j==0 else ['','',''])
        a.tick_params(length=0,pad=2.4,labelsize=7.5,colors=slate)
        # Anchor the numbers inside each map. Short ticks indicate the exact edges.
        a.tick_params(axis='x',length=1.6,width=.55,pad=3.6)
        first,last=a.get_xticklabels()
        first.set_ha('left')
        last.set_ha('right')
        for edge in a.spines.values():edge.set_visible(False)
        cells.append(pd.DataFrame(dict(family=r.family,model=r.model,lucaMa=X.ravel(),duplicationMa=Y.ravel(),fold=z.ravel(),rateClass=np.where(valid,np.digitize(z,bins),-1).ravel())))
    label(95.3,175,'Assumed LUCA age (Ga)',ink,8,False,'center')
    ax.add_patch(Rectangle((133,173.5),4,3,fc=invalid,ec=hatch,lw=.35,hatch='////'))
    label(139,175,'Duplication at or after LUCA',ink,7.45)
    layer('2','C',pd.concat(cells))
