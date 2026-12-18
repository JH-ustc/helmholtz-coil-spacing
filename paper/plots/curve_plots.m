function curve_plots(out)
% CURVE_PLOTS  用论文原有的 Q5 有限元结果和圆环积分结果绘制图 2、3、4。
% 运行 curve_plots 将 PDF 图件写入 figures、可编辑 FIG 写入 plots/results。
% 可用 curve_plots('目录') 另存三幅图。此脚本不修改图 5 或原计算数据。
root = fileparts(mfilename('fullpath'));
if nargin == 0
    out = fullfile(root,'..','figures');
end
if ~isfolder(out), mkdir(out); end
results = fullfile(root,'results');
tmp = load(fullfile(results,'simulation.mat'),'S');
S = tmp.S; D = S.results; T = S.tolerance; A = S.scan;
C = readtable(fullfile(root,'minimax_profiles.csv'),'TextType','string');
C = C(C.method=="integral" & C.s>=.98 & C.s<=1.04,:);
assert(height(C)==61 && all(abs(diff(C.s)-.001) < 1e-12))
assert(all(abs(D.L_over_R(end-1:end)-.30)<1e-12))
assert(height(S.profiles)==301 && height(A)==201)
en = 'Times New Roman'; cn = 'SimSun';
black = [0 0 0]; red = [.78 .06 .09]; gray = [.48 .48 .48];
colors = [black; red]; marks = {'s','o'};
names = {'细棒','圆片'};
% 图 2。每条曲线均保留 301 个等间距位置。非中心零点由原求根程序给出。
f = newcanvas('图 2  样品内的剩余场',423);
for j=1:2
    a = axisbox(f,[.097+(j-1)*.493 .187 .388 .680],16);
    xlim(a,[0 1]); xticks(a,0:.2:1); xtickformat(a,'%.1f')
    if j==1
        ylim(a,[-9000 2200]); yticks(a,-8000:2000:2000);
        xl='|\itz\rm| / \itL'; panel(a,'(a)  轴向细棒');
    else
        ylim(a,[-4100 1100]); yticks(a,-4000:1000:1000);
        xl='\rho / \itL'; panel(a,'(b)  中面薄圆片');
    end
    xlabel(a,xl,'FontSize',19); ylabel(a,'\ite\rm (ppm)','FontSize',18);
    plot(a,[0 1],[0 0],':','Color',gray,'LineWidth',1.0,'HandleVisibility','off');
    p = plot(a,S.profiles.u,S.profiles{:,2*j},'--','Color',black,'LineWidth',1.85);
    q = plot(a,S.profiles.u,S.profiles{:,2*j+1},'-','Color',red,'LineWidth',2.1);
    z = T.interior_zero_u(j);
    plot(a,z,0,'o','MarkerFaceColor','w','MarkerEdgeColor',red,'MarkerSize',9,'LineWidth',2.0);
    text(a,z,.114*diff(ylim(a)),sprintf('%.3f',z),'HorizontalAlignment','center', ...
        'FontName',en,'FontSize',16,'Color',black);
    leg=legend(a,[p q],{'经典间距','最优间距'},'Location','southwest','Box','off',...
        'FontName',cn,'FontSize',16,'AutoUpdate','off');
    leg.ItemTokenSize=[36 15];
    fprintf('profile %d: u0=%.9f, endpoint %.4f ppm\n',j,z,q.YData(end))
end
saveplot(f,'profiles');

% 图 3。连接 61 个真实扫点，方块每隔 5 步绘出，红圈给出网格最小值。
f = newcanvas('图 3  共用间距的两种评价指标',318);
for j=1:2
    a = axisbox(f,[.076+(j-1)*.507 .218 .390 .622],15.6);
    if j==1
        vals=C.max_ratio; yl=[.80 2.45]; ticks=1:.4:2.2;
        yn='\itF'; s0=1; letter='(a)'; noteX=1.0105; noteY=1.78;
    else
        vals=C.max_raw_ppm; yl=[1850 4500]; ticks=2000:1000:4000;
        yn='\itG\rm (ppm)'; s0=1.01; letter='(b)'; noteX=1.013; noteY=3370;
    end
    desc={'相对经典值的较大残差比','两种样品中较大的残差'};
    panel(a,[letter '  ' desc{j}])
    xlim(a,[.979 1.041]); xticks(a,.98:.01:1.04); xtickformat(a,'%.2f');
    ylim(a,yl); yticks(a,ticks);
    a.XAxis.MinorTickValues=.98:.005:1.04;
    if j==1, ytickformat(a,'%.1f'); a.YAxis.MinorTickValues=.8:.1:2.4;
    else, a.YAxis.MinorTickValues=2000:250:4500; end
    xlabel(a,'\itd/R','FontSize',19); ylabel(a,yn,'FontSize',18);
    plot(a,[1 1],yl,'--','Color',gray,'LineWidth',1.35);
    [v,idx] = min(vals);
    assert(abs(C.s(idx)-s0)<1e-12)
    plot(a,C.s,vals,'-s','Color',black,'MarkerIndices',1:5:height(C),...
        'MarkerFaceColor',black,'MarkerSize',5.7,'LineWidth',1.70);
    plot(a,C.s(idx),v,'o','MarkerEdgeColor',red,'MarkerFaceColor','w','MarkerSize',10.2,'LineWidth',2.3);
    plot(a,[C.s(idx)+.00065,noteX],[v+.07*diff(yl),noteY-.075*diff(yl)],'-','LineWidth',1,'Color',red);
    text(a,noteX,noteY,sprintf('\\itd/R\\rm = %.3f',C.s(idx)),'Color',red,...
        'HorizontalAlignment','center','FontName',en,'FontSize',16.5);
    fprintf('criterion %d: grid minimum s=%.3f, value %.7f\n',j,C.s(idx),v)
end
saveplot(f,'criteria');

% 图 4。左图是 201 个间距的残差比，右图用二阶理论预报与有限元计算比较。
f = newcanvas('图 4  残差比与间距修正',480);
a=axisbox(f,[.075 .186 .399 .675],17);
panel(a,'(a)  间距扫描');
xlim(a,[.9 1.10]); xticks(a,.90:.05:1.10); xtickformat(a,'%.2f')
ylim(a,[0 4.25]); yticks(a,0:4)
xlabel(a,'\itd/R','FontSize',20); ylabel(a,'\eta(\its\rm) / \eta(1)','FontSize',19);
plot(a,[1 1],[0 2.81],':','Color',gray,'LineWidth',1.15);
plot(a,[.9 1.10],[1 1],':','Color',gray,'LineWidth',1.15);
ls={'-','--'}; h=gobjects(1,2);
for j=1:2
    y=A{:,j+1}/D.base_fem_ppm(end-2+j);
    h(j)=plot(a,A.s,y,ls{j},'Color',colors(j,:),'LineWidth',2.15);
    x=T.s_opt(j); v=D.ratio(end-2+j);
    plot(a,x,v,marks{j},'Color',colors(j,:),'MarkerFaceColor',colors(j,:),'MarkerSize',8)
    text(a,x,.825,sprintf('%.5f',x),'HorizontalAlignment','center','FontName',en,...
        'FontSize',15.7,'Color',colors(j,:));
    fprintf('spacing %d: s*=%.9f, ratio %.8f\n',j,x,v)
end
leg=legend(a,h,names,'Location','north','Orientation','horizontal','Box','off',...
    'FontName',cn,'FontSize',17,'AutoUpdate','off');
leg.ItemTokenSize=[32 15];
text(a,1,3.17,'\itL/R\rm = 0.30','HorizontalAlignment','center','FontName',en,...
    'FontSize',16.5,'BackgroundColor','w','Margin',1);
a=axisbox(f,[.579 .186 .398 .675],17);
panel(a,'(b)  二阶近似与有限元结果');
xlim(a,[0 .095]); xticks(a,[0 .03 .06 .09]); xtickformat(a,'%.2f');
ylim(a,[-3.6 4.40]); yticks(a,-3:4);
xlabel(a,'(\itL/R\rm)^2','FontSize',20)
ylabel(a,'(\itd\rm_{\ast}/\itR\rm - 1) (%)','FontSize',18);
plot(a,[0 .095],[0 0],':','Color',gray,'LineWidth',1.2);
a.YAxis.MinorTickValues=-3.5:.5:4.0;
for j=1:2
    B=D(j:2:end,:); shown=B.L_over_R>=.075;
    th=100*([1;B.s_theory2]-1);
    plot(a,[0;B.L_over_R.^2],th,'--','LineWidth',1.75,'Color',colors(j,:));
    h(j)=plot(a,B.L_over_R(shown).^2,100*(B.s_fem(shown)-1),marks{j},...
        'Color',colors(j,:),'MarkerFaceColor','w','MarkerSize',8.4,'LineWidth',1.9);
    assert(nnz(shown)==10)
end
leg=legend(a,h,names,'Location','northwest','Box','off','FontName',cn,'FontSize',17);
leg.ItemTokenSize=[26 15];
saveplot(f,'spacing');
disp('CURVES VERIFIED')

    function fig=newcanvas(name,H)
        fig=figure('Visible','off','Name',name,'NumberTitle','off','Color','w',...
            'Units','points','Position',[20 25 870 H*.75],...
            'DefaultAxesFontName',en,'DefaultTextFontName',en);
    end
    function ax=axisbox(fig,pos,sz)
        ax=axes('Parent',fig,'Position',pos,'Box','on','TickDir','in','XMinorTick','on',...
            'YMinorTick','on','TickLength',[.018 .018],'LineWidth',1.25,'Layer','top',...
            'XColor','k','YColor','k','FontName',en,'FontSize',sz,'Color','w');
        hold(ax,'on'); grid(ax,'off'); ax.Toolbar.Visible='off';
    end
    function panel(ax,t)
        text(ax,0,1.104,t,'Units','normalized','VerticalAlignment','middle',...
            'HorizontalAlignment','left','FontName',cn,'FontSize',18,'Color','k');
    end
    function saveplot(fig,name)
        annotation(fig,'rectangle',[.006 .008 .988 .984],'Color','w','LineWidth',.1);
        drawnow
        savefig(fig,fullfile(results,[name '.fig']),'compact');
        exportgraphics(fig,fullfile(out,[name '.pdf']),'ContentType','vector','BackgroundColor','white');
        close(fig);
    end
end
