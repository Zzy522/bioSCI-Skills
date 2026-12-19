"""All rows contribute. Line panels use exact time or non-overlapping equal-duration bins."""
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
import numpy as np
from helpers import write_csv,check
from sci_style import RC,grid,panel,series_colors,shared_legend,save_figure,grouped_bars,MARKERS

def export(cfg,charts,residues,summaries,stats,out):
    labels=list(charts)
    low,high=cfg['window_ps']
    archive=cfg.get('archive',False)
    num=len(labels)
    colors=series_colors(labels,out/'colors.json')
    keys=['whole','pocket','recall','closest']
    titles=['Ligand displacement','Pocket backbone','Initial contacts retained','Closest protein contact']
    units=['RMSD (Å)','RMSD (Å)','Retention (%)','Distance (Å)']
    binned=[]
    for lab,(table,xtc) in charts.items():
        if archive:
            for right in range(50,2001,50):
                l=right-50
                entry=dict(id=lab,t_ps=right-25,left_ps=l,right_ps=right)
                for j,src in enumerate([table,xtc]):
                    sub=[r for r in src if (l<r['t_ps']<=right or r['t_ps']==l==0)]
                    entry[['n_table','n_xtc'][j]]=len(sub)
                    for k in keys[2*j:2*j+2]:
                        entry[k]=np.mean([r[k] for r in sub])
                binned.append(entry)
        else:
            binned.extend(dict(id=lab,t_ps=r['t_ps'],**{k:r[k] for k in keys}) for r in xtc)
    write_csv(out/'trends.csv',binned)
    scale=1000 if max(e['t_ps'] for e in binned)>=1000 else 1
    with mpl.rc_context({**RC,'path.simplify':False, 'font.family':'sans-serif', 'font.sans-serif':['Arial','Helvetica','DejaVu Sans'], 'font.size':7, 'svg.fonttype':'none', 'pdf.fonttype':42}):
        fig,axs=grid(2,2,width_mm=183,height_mm=121,legend=True)
        for i,(ax,k) in enumerate(zip(axs.flat,keys)):
            panel(ax,'abcd'[i],titles[i])
            handles=[]
            for j,lab in enumerate(labels):
                sel=[r for r in binned if r['id']==lab]
                t=np.array([r['t_ps'] for r in sel])/scale
                y=np.array([r[k] for r in sel])*(100 if k=='recall' else 1)
                handles.append(ax.plot(t,y,color=colors[lab],lw=1.05 if len(t)<100 else .52,
                    marker=MARKERS[j],markersize=3,markevery=(j%max(1,len(t)//10),max(1,len(t)//10)),markeredgewidth=.35,markeredgecolor='white')[0])
            ax.set_ylabel(units[i])
            ax.set_xlabel('Time (ns)' if scale==1000 else 'Time (ps)')
            ax.xaxis.set_major_locator(MaxNLocator(5))
            ax.yaxis.set_major_locator(MaxNLocator(5))
            ax.ticklabel_format(useOffset=False)
            if archive: ax.set_xlim(0,2)
            if k=='recall':
                bot,top=ax.get_ylim()
                ax.set_ylim(max(0,bot-2),min(105,top+2))
        shared_legend(fig,handles,labels)
        save_figure(fig,out/'Dynamics')
        plt.close(fig)
        native=[r for r in residues if r['id']==labels[0] and r['native']]
        pages=[]
        for start in range(0,len(native),18):
            chunk=native[start:start+18]
            page='Contacts'+(f'_{start//18+1}' if len(native)>18 else '')
            pages.append(page)
            fig,axs=grid(2,1,width_mm=183,height_mm=118,legend=True,bottom_pt=38)
            for i,(ax,k) in enumerate(zip(axs.flat,['occupancy','ca_rmsf_A'])):
                panel(ax,'ab'[i],['Initial contact residues','Local mobility'][i])
                xt=[('His' if r['name'] in ('HIE','HID','HIP') else r['name'].title())+'\n'+str(r['residue']) for r in chunk]
                values={lab:[r[k]*(100 if i==0 else 1) for r in residues if r['id']==lab and r['native']][start:start+18] for lab in labels}
                handles=grouped_bars(ax,xt,values,colors,percent=i==0)
                ax.set_ylabel(['Occupancy (%)','Cα RMSF (Å)'][i])
                ax.set_xlim(-.55,len(chunk)-.45)
            shared_legend(fig,handles,labels)
            save_figure(fig,out/page)
            plt.close(fig)
    fmt=lambda k: f"{stats[k]['mean']:.3f}"+(f" ± {stats[k]['sd']:.3f}" if num>1 else '')
    count=summaries[0]
    compare=f"作为采样间隔对照，若仅用末段每条 {count['xtc_frames']} 帧留存坐标，配体 RMSD 为 {fmt('whole_xtc_only')} Å。" if archive else '需核实重复是否来自不同初速度或独立起点。'
    source=('归档回放。每条重复的 RMSD 来自 2 ps 间隔的原始统计表，接触指标来自留存 XTC。0–250 ps 的坐标间隔为 2 ps，260–2,000 ps 为 10 ps。每点为 50 ps 不重叠时间窗内所有对应观测的均值，绘于窗中心，左开右闭，首窗含 0 ps。' if archive else '用户轨迹复算。曲线使用全部实际留存时刻，无平滑。')
    source_en=('Panels a and b use archived 2-ps statistics, c and d use retained coordinates (every 2 ps through 250 ps and every 10 ps thereafter). Points represent all observations in successive 50-ps bins plotted at their centers. The first bin includes time zero. Other bins exclude their left endpoint.' if archive else 'Lines connect the supplied trajectory observations at their recorded times.')
    title=cfg.get('name','Complex')
    fit=cfg.get('fit_A',8)
    con=cfg.get('contact_A',4)
    (out/'Results.md').write_text(f"""# {title}

{source}

汇总窗口为 {low:g} < t ≤ {high:g} ps。每条重复使用 {count['rmsd_frames']} 个 RMSD 观测和 {count['xtc_frames']} 帧接触坐标。先在各重复内平均，后对 {num} 条重复等权汇总。{'± 表示重复均值的样本标准差。' if num>1 else '仅一条轨迹，不估计重复间标准差。'}配体重原子 RMSD 为 **{fmt('whole')} Å**，口袋主链 RMSD 为 {fmt('pocket')} Å。时间帧相关，不能充当独立重复。{compare}

配体原子映射固定，以输入 GRO 为参考，仅拟合口袋主链。{'示例使用最小化前坐标。短程观察受截断封端、末端弱约束、质子化及力场假设影响。' if archive else '请补充具体参考态、参数化与约束假设。'}仅描述窗口内的几何变化，不能据此判断长期稳定性、收敛、亲和力或活性。接触距离本身不能证明氢键。

## 独立图注

**Dynamics · {title}**　a，配体重原子 RMSD。b，口袋主链 RMSD。c，起始蛋白接触残基的保留百分比。d，蛋白与配体最近重原子距离。取起始配体 {fit:g} Å 内蛋白残基的 N、Cα、C、O 作刚体拟合，配体不参与拟合。接触阈值为重原子间距小于 {con:g} Å。图例代表 {num} 条重复。{source}

**{', '.join(pages)} · {title}**　a，初始接触残基在汇总窗内的接触占有率。b，同一批残基的 Cα 相对于各自时间均值的均方根波动。逐重复统计，窗口 {low:g} < t ≤ {high:g} ps，每条 {count['xtc_frames']} 帧，零占有率的柱高为零。两图的图例顺序均为 {', '.join(labels)}。

**Dynamics · {title}.** a, Ligand heavy-atom RMSD. b, Pocket backbone RMSD. c, Fraction of initial protein contact residues retained. d, Minimum protein–ligand heavy-atom distance. Structures were fitted to the reference using only backbone N, Cα, C and O atoms of protein residues within {fit:g} Å of the initial ligand. Ligand atom identities were fixed. Contacts required a heavy-atom distance below {con:g} Å. Colors and markers denote individual runs (n = {num}). {source_en}

**Contacts · {title}.** a, Contact occupancy of each initial contact residue. b, Cα root-mean-square fluctuation about its run-specific mean after the same fit. Bars show individual runs (n = {num}, {count['xtc_frames']} coordinate frames per run, {low:g} < t ≤ {high:g} ps).
""",encoding='utf-8')
