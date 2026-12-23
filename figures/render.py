"""Draw the stronger deterministic comparison from sampled rows and exact demand polygons."""
import argparse
from fractions import Fraction as F
from pathlib import Path
import json
from sample import ROOT, C, R, curve, sp, LotteryMenuMechanism, compact_menu
from src.mechanism import closed_demand_poly, menu_expected_revenue
from src.poly_utils import twice_area, require

HERE=Path(__file__).resolve().parent
PREAMBLE=r"""\begin{tikzpicture}[x=1cm,y=1cm,font=\small,inner sep=1.5pt,line join=round]
\definecolor{nav}{HTML}{154273}
\definecolor{redline}{HTML}{B5332B}
\definecolor{pine}{HTML}{147453}
\definecolor{ochre}{HTML}{B95600}
\definecolor{gridline}{HTML}{D6E0E8}
\definecolor{tick}{HTML}{354F67}
"""
def pos(x,y):
    return f'({float(x):.6f},{float(y):.6f})'


def label(out,x,y,text,style=''):
    out.append(r'\node[text=nav,'+style+'] at '+pos(x,y)+' {'+text+'};')


def path(out,xy,style):
    if len(xy)>1:
        out.append(r'\draw['+style+'] '+' -- '.join(pos(x,y) for x,y in xy)+';')


def legend(out,x,y,entries):
    for caption,style,width in entries:
        path(out,[(x,y),(x+.62,y)],style)
        label(out,x+.71,y,caption,'anchor=west')
        x+=width


def panel(out,left,W,H,xmin,xmax,ymin,ymax,xticks,yticks,title,xlabel,ylabel):
    out.append(r'\begin{scope}[xshift='+str(left)+'cm]')
    def xy(x,y):
        return W*(x-xmin)/(xmax-xmin),H*(y-ymin)/(ymax-ymin)
    for x,txt in xticks:
        X=xy(x,0)[0]
        path(out,[(X,0),(X,H)],'gridline,thin')
        label(out,X,-.11,txt,'anchor=north,text=tick')
    for y,txt in yticks:
        Y=xy(0,y)[1]
        path(out,[(0,Y),(W,Y)],'gridline,thin')
        label(out,-.11,Y,txt,'anchor=east,text=tick')
    label(out,W/2,H+.44,title,r'font=\bfseries')
    label(out,W/2,-.75,xlabel)
    if ylabel:
        label(out,-1.22,H/2,ylabel,'rotate=90')
    return xy


def done(out,W,H):
    out.append(r'\draw[nav,line width=.65pt] (0,0) rectangle '+pos(W,H)+';')
    out.append(r'\end{scope}')


def save(out,file):
    file.write_text(PREAMBLE+'\n'.join(out)+'\n'+r'\end{tikzpicture}'+'\n')


def spotlight():
    w=F('.86'),F('.42')
    v=F('.91'),F('.35')
    a,b,p=(F(z) for z in curve.menu(*map(sp.Rational,w)))
    strong=[(F(0),F(0),F(0)),(F(1),F(0),a+C),(F(0),F(1),b),(F(1),F(1),p+C)]
    mech=LotteryMenuMechanism()
    full=compact_menu(mech.menu(w))
    require(set(full)=={(y,x,z) for x,y,z in compact_menu(mech.menu(w[::-1]))},'orientation')
    row=[menu_expected_revenue(m) for m in (strong,full)]
    from benchmark import outcome
    profiles=[]
    for own in (v,(v[0],F('.370005'))):
        profiles.append(dict(v=own,benchmark=outcome(own,w),randomized=mech.evaluate_profile(own,w)))
    return strong,full,dict(w=w,benchmark_row=strong,conditional_payments=row,profiles=profiles)


def demand(strong,full,folder):
    out=[]
    W=H=5.45
    ticks=[(x/4,'$'+str(x/4).rstrip('0').rstrip('.')+'$') for x in range(5)]
    count=0
    for index,menu in enumerate((strong,full)):
        title=[r'(a) Deterministic benchmark $\mathcal B$',r'(b) Randomized menu $\mathcal M$'][index]
        xy=panel(out,7.3*index,W,H,0,1,0,1,ticks,ticks,title,r'Value $v_1$',r'Value $v_2$' if not index else '')
        corners={(x,y):p for x,y,p in menu if x in (0,1) and y in (0,1)}
        for option in menu:
            x,y,p=option
            points=closed_demand_poly(menu,option)
            if len(points)<3 or twice_area(points)<=0:
                continue
            color={(0,0):'gray!7',(1,0):'pine!24',(0,1):'cyan!13!gray!19',(1,1):'nav!31'}.get((x,y))
            if not color:
                color='orange!'+str(25+int(60*y))
                count+=1
            out.append(r'\path[fill='+color+r',draw=nav!78,line width=.20pt] '+
                       ' -- '.join(pos(*xy(a,b)) for a,b in points)+' -- cycle;')
        for p,q,s in ((.33,.41,'Exit'),(.27,.806,'Item 2'),(.837,.806,'Bundle')):
            label(out,*xy(p,q),s)
        label(out,*xy(.75,.095),'Item 1','text=pine')
        path(out,[xy(.835,.095),xy(.958,.095)],'pine,->')
        xx,yy=xy(.91,.35)
        out.append(r'\fill[redline] '+pos(xx,yy)+' circle (1.65pt);')
        path(out,[xy(.66,.35),xy(.885,.35)],'redline,->')
        label(out,*xy(.62,.35),'$v$','text=redline')
        if index:
            a,b,p=[float(z[2]) for z in strong[1:]]
            path(out,[xy(a,0),xy(a,p-a),xy(p-b,b),xy(0,b)],'nav,densely dashed,line width=.77pt')
            label(out,*xy(.501,.52),'Partial bundles','text=ochre')
            path(out,[xy(.729,.52),xy(.968,.412)],'ochre,->')
        done(out,W,H)
    save(out,folder/'benchmark_demand.tex')
    return count


def prices(data,strong,full,folder):
    out=[]
    W,H=4.55,4.3
    ticks=[(v/4,t) for v,t in enumerate(['0','.25','.50','.75','1'])]
    colors=['nav','pine','redline']
    for i,n in enumerate((1,3)):
        max_y=[1.65,1.95][i]
        yt=[(.5+j*.25,f'{.5+j*.25:.2f}') for j in range(5+i)]
        xy=panel(out,5.9*i,W,H,0,1,.45,max_y,ticks,yt,
                 ['(a)','(b)'][i]+r' $w_2='+['0.20','0.60'][i]+'$',r'Opponent report $w_1$', 'Price' if not i else '')
        rows=[r for r in data['slices'] if F(r['w'][1])==F(n,5)]
        path(out,[(R*W,0),(R*W,H)],'tick,densely dotted')
        for k in range(3):
            for key in ('posted','benchmark'):
                tracks=[[]]
                for r in rows:
                    if r[key] is None:
                        tracks.append([])
                        continue
                    y=r[key][k]
                    require(.45<=y<=max_y,'price range')
                    tracks[-1].append(xy(float(F(r['w'][0])),y))
                for track in tracks:
                    path(out,track,colors[k]+(',line width=1.05pt' if key=='posted' else
                        '!65!black,dash pattern=on 3pt off 2pt,line width=.83pt,preaction={draw=white,line width=1.35pt}'))
        done(out,W,H)
    xy=panel(out,11.97,W,H,0,1,.905,1.31,ticks,[(x,f'{x:.2f}') for x in (.95,1.05,1.15,1.25)],
             r'(c) Prices for $(1,s)$',r'Share $s$ of item 2','')
    edge=sorted((float(y),float(p)) for x,y,p in full if x==1)
    a,p=map(float,(strong[1][2],strong[3][2]))
    path(out,[xy(0,a),xy(1,p)],'nav,dashed,line width=.9pt')
    path(out,[xy(s,y) for s,y in edge],'redline,line width=1pt')
    for s,y in edge:
        out.append(r'\fill[redline] '+pos(*xy(s,y))+' circle (1pt);')
    label(out,*xy(.258,1.21),'Chord of $\\mathcal B$','text=nav')
    path(out,[xy(.315,1.185),xy(.521,1.1134)],'nav,->')
    label(out,*xy(.735,1.027),r'$\mathcal M$ offers','text=redline')
    path(out,[xy(.72,1.053),xy(.612,1.112)],'redline,->')
    done(out,W,H)
    legend(out,.33,-1.39,[('Item 1','nav,very thick',2.6),('Item 2','pine,very thick',2.6),
                       ('Bundle','redline,very thick',2.9),(r'$\mathcal M$ (a,b)','tick,thick',3.2),
                       (r'$\mathcal B$ (a,b)','tick,dashed,thick',3.)])
    save(out,folder/'benchmark_prices.tex')

def series(data):
    import math
    cum=[0.,0.,0.]
    result=[]
    for i,(a,b) in enumerate(zip(data['cuts'],data['cuts'][1:])):
        rows=[row for row in data['nodes'] if row[0]==i]
        mass=math.fsum(row[3] for row in rows)
        require(abs(mass-(b*b-a*a))<1e-12,'wrong integration area')
        delta=[math.fsum(row[3]*(row[j]-row[k]) for row in rows)*1e6
               for j,k in ((4,6),(4,5),(5,6))]
        cum=[a1+a2 for a1,a2 in zip(cum,delta)]
        prob=math.fsum(row[3]*row[7] for row in rows)/mass*100
        require(abs(cum[0]-cum[1]-cum[2])<1e-7,'decomposition')
        result.append(dict(through=b,total=cum[0],lottery=cum[1],corners=cum[2],
                           midpoint=(a+b)/2,per_buyer=delta[1]/(2*mass),percent=prob))
    return result


def decomposition(items,folder):
    import math
    out=[]
    W,H=6.12,4.54
    xt=[(x/10,'$'+str(x/10)+'$') for x in range(4,11)]
    bounds=[r[key] for group in items for r in group for key in ['total','lottery','corners']]
    low=500*math.floor((min(bounds)-65)/500)
    high=500*math.ceil((max(bounds)+65)/500)
    yt=[(z,str(z//1000) +'k' if z else '0') for z in range(math.ceil(low/1000)*1000,high+1,1000)]
    xy=panel(out,0,W,H,.40,1.,low,high,xt,yt,r'(a) Cumulative revenue difference',
             r'Cutoff $\tau$','Total difference (ppm)')
    path(out,[xy(.4,0),xy(1,0)],'tick,dashed')
    for i,group in enumerate(items):
        for name,style in [('corners','nav,dashed'),('lottery','pine,dash dot'),('total','redline')]:
            path(out,[xy(r['through'],r[name]) for r in group],
                 style+(',line width=1.12pt' if i==len(items)-1 else ',opacity=.32,line width=.77pt'))
    done(out,W,H)
    legend(out,-.38,-1.38,[(r'$\mathcal M-\mathcal B$','redline,thick',2.62),
                         (r'$\mathcal M-\mathcal D$','pine,dash dot,thick',2.62),
                         (r'$\mathcal D-\mathcal B$','nav,dashed,thick',2.62)])
    high=1000*math.ceil(max(r['per_buyer'] for group in items for r in group)/1000+.1)
    low=min(0,1000*math.floor(min(r['per_buyer'] for group in items for r in group)/1000))
    axis=.5*math.ceil(max(r['percent'] for group in items for r in group)*2+.15)
    xy=panel(out,8.24,W,H,.40,1.,low,high,xt,[(z,str(z//1000)+'k' if z else '0') for z in range(math.ceil(low/1000)*1000,high+1,1000)],
             '(b) Within each interval',r'Maximum opponent value','Gain per buyer (ppm)')
    for i in range(round(axis*2)+1):
        label(out,W+.09,H*i/(axis*2),f'{i*.5:.1f}'+r'\%','text=ochre,anchor=west')
    for i,group in enumerate(items):
        gain,prob=[],[]
        for row in group:
            if row['midpoint']<.4:
                continue
            gain.append(xy(row['midpoint'],row['per_buyer']))
            prob.append((xy(row['midpoint'],0)[0],H*row['percent']/axis))
        opacity='' if i==len(items)-1 else ',opacity=.32'
        path(out,gain,'pine,line width=1.12pt'+opacity)
        path(out,prob,'ochre,dashed,line width=1pt'+opacity)
    done(out,W,H)
    legend(out,8.05,-1.38,[(r'$\mathcal M-\mathcal D$','pine,thick',2.66),
                           ('Fractional choice','ochre,dashed,thick',3.)])
    save(out,folder/'benchmark_gain.tex')


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--samples',type=Path,nargs='+',default=[HERE/'sample.json',HERE/'finer.json'])
    parser.add_argument('--folder',type=Path,default=ROOT/'paper')
    args=parser.parse_args()
    data=[json.loads(p.read_bytes()) for p in args.samples]
    require(all(d['cuts']==data[0]['cuts'] and d['slices']==data[0]['slices'] for d in data),
            'different cutoffs or slices')
    strong,full,example=spotlight()
    example['active_fractional_options']=demand(strong,full,args.folder)
    prices(data[-1],strong,full,args.folder)
    items=[series(d) for d in data]
    decomposition(items,args.folder)
    print(json.dumps(dict(example=example,numerical_estimates=[
          dict(order=d['order'],nodes=len(d['nodes']),curve=group) for d,group in zip(data,items)]),
          default=str,indent=2))


if __name__=='__main__':
    main()
