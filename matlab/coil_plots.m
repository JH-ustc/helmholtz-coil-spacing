function coil_plots(S,showPlots)
% COIL_PLOTS 仿真诊断图。论文终稿使用 paper/plots 中的脚本。
if nargin<2, showPlots=usejava('desktop'); end
out=fullfile(fileparts(mfilename('fullpath')),'results');
if nargin<1 || isempty(S), S=load_coil_results(); end
visible='off'; if showPlots, visible='on'; end
ff='Microsoft YaHei';
if ~any(strcmpi(listfonts,ff)), ff=get(groot,'DefaultAxesFontName'); end
ink=[.09 .18 .26]; gray=[.32 .41 .48]; teal=[0 .40 .47]; rust=[.79 .28 .12];
colors=[teal;rust]; names={'细棒','圆片'}; symbols={'o','d'};
D=S.results; P=S.tolerance; A=S.scan;

% 两幅图将同一尺寸下的调距和不同尺寸下的修正分开。
f=newfig('最优间距与样品尺寸',1180,480);
ax=axisAt([.082 .185 .39 .685]);
heading(ax,'(a)   最优间距分居半径两侧');
xlim(ax,[.90,1.10]); ylim(ax,[0 4.05]); xticks(ax,.90:.05:1.10); xtickformat(ax,'%.2f');
yticks(ax,0:1:4);
plot(ax,[1 1],[0 3.44],'--','Color',gray,'LineWidth',1.1);
yline(ax,1,':','Color',gray,'LineWidth',1.1);
for j=1:2
    y=A{:,1+j}/D.base_fem_ppm(end-2+j);
    plot(ax,A.s,y,'Color',colors(j,:),'LineWidth',2.5);
    xx=P.s_opt(j); yy=D.ratio(end-2+j);
    plot(ax,xx,yy,symbols{j},'MarkerSize',8,'Color','w','MarkerFaceColor',colors(j,:),'LineWidth',1);
    if j==1, tx=xx+.004; align='left'; else, tx=xx-.004; align='right'; end
    text(ax,tx,.21,sprintf('%.5f',xx),'FontName',ff,'FontSize',11,'Color',colors(j,:),'HorizontalAlignment',align,'FontWeight','bold');
end
label(ax,.913,3.57,'细棒',teal); label(ax,1.063,3.57,'圆片',rust);
text(ax,1,3.70,'L/R = 0.30','Color',ink,'FontName',ff,'FontSize',11,'HorizontalAlignment','center','BackgroundColor','w');
xlabel(ax,'间距比  d/R'); ylabel(ax,'相对均方根残差  \eta(s) / \eta(1)');
ax=axisAt([.577 .185 .397 .685]);
heading(ax,'(b)   间距修正随样品尺寸变化');
xlim(ax,[0 .094]);ylim(ax,[-3.6 4.35]);xticks(ax,[0 .03 .06 .09]);yticks(ax,-3:1:4);
yline(ax,0,'-','Color',gray,'LineWidth',1);
for j=1:2
    b=D(j:2:end,:); col=colors(j,:);
    plot(ax,[0;b.L_over_R.^2],100*([1;b.s_theory2]-1),'--','LineWidth',1.6,'Color',col);
    plot(ax,b.L_over_R(3:end).^2,100*(b.s_fem(3:end)-1),symbols{j},'MarkerFaceColor','w','MarkerEdgeColor',col,'MarkerSize',6.5,'LineWidth',1.6);
end
label(ax,.070,3.64,'细棒',teal); label(ax,.068,-3.00,'圆片',rust);
text(ax,.003,3.86,'虚线  二阶近似','FontName',ff,'FontSize',11,'Color',gray);
text(ax,.003,3.32,'空心点  有限元','FontName',ff,'FontSize',11,'Color',gray);
xlabel(ax,'相对尺寸的平方  (L/R)^2'); ylabel(ax,'间距相对变化  100(d_*/R - 1)  (%)');
writefig(f,'spacing');

% 中心子午面，镜像恢复负轴，统一着色。并非只画轴向分量。
f=newfig('中心区剩余磁场',1250,466);
M=S.map; N=find(M.r<=.30000001,1,'last');
idx=[N:-1:2 1:N]; X=[-flipud(M.r(2:N));M.r(1:N)];
lut=[.96 .98 1;.71 .89 .91;.25 .69 .73;.025 .46 .55;.085 .28 .43;.14 .135 .27];
colormap(f,interp1(linspace(0,1,size(lut,1)),lut,linspace(0,1,256),'pchip'));
Y=asinh(hypot(M.er,M.ez)/500);
mx=ceil(max(Y(idx,idx,:),[],'all')*10)/10;
titles={'圆片最优','经典间距','细棒最优'};
for k=1:3
    ax=axisAt([.067+(k-1)*.284 .157 .252 .676]);
    imagesc(ax,X,X,Y(idx,idx,k)'); set(ax,'YDir','normal','Layer','top','XGrid','off','YGrid','off','Box','on');
    clim(ax,[0,mx]); axis(ax,'image'); xlim(ax,[-.30,.30]); ylim(ax,[-.30,.30]);
    xticks(ax,[-.3 -.15 0 .15 .3]); yticks(ax,[-.3 -.15 0 .15 .3]);
    contour(ax,X,X,Y(idx,idx,k)',asinh([1000 5000]/500),'Color',[.98 .99 1],'LineWidth',1);
    xline(ax,0,':','Color',[.22 .31 .4]); yline(ax,0,':','Color',[.22 .31 .4]);
    xlabel(ax,'横向位置  x/R'); if k==1, ylabel(ax,'轴向位置  z/R'); else, yticklabels(ax,{});end
    title(ax,sprintf('%s     d/R = %.5f',titles{k},M.s(k)),'FontName',ff,'FontWeight','bold','Color',ink,'FontSize',13);
end
pos=ax.Position;
cb=colorbar(ax,'Location','eastoutside');
ax.Position=pos; cb.Position=[.905 .158 .015 .675]; cb.FontSize=10.5; cb.FontName=ff;
ticks=[0 250 500 1000 2000 5000 10000 20000 40000];
ticks=ticks(asinh(ticks/500)<mx);
cb.Ticks=asinh(ticks/500); cb.TickLabels=cellstr(string(ticks)); cb.Color=ink;
annotation(f,'textbox',[.895 .849 .085 .065],'String','ppm','EdgeColor','none','Color',ink,'FontSize',12,'FontName',ff);
writefig(f,'field');

% 局部有符号偏差，位置用样品半尺寸归一化。
f=newfig('沿样品的补偿误差',1180,424);
for j=1:2
    ax=axisAt([.092+(j-1)*.493 .19 .38 .658]); xlim(ax,[0 1]);
    if j==1, ylim(ax,[-9000 2000]); ttl='(a)   细棒沿轴向'; xlab='沿棒位置  |z|/L';
    else, ylim(ax,[-4050 1000]); ttl='(b)   圆片沿径向'; xlab='圆片半径位置  r/L'; end
    heading(ax,ttl);
    plot(ax,[0 1],[0 0],'-','Color',gray,'LineWidth',1);
    p=plot(ax,S.profiles.u,S.profiles{:,2*j},'--','Color',gray,'LineWidth',2.0);
    q=plot(ax,S.profiles.u,S.profiles{:,2*j+1},'Color',colors(j,:),'LineWidth',2.5);
    u0=P.interior_zero_u(j);
    plot(ax,u0,0,symbols{j},'MarkerFaceColor',colors(j,:),'Color','w','MarkerSize',9);
    text(ax,u0,.105*diff(ylim(ax)),sprintf('%.3f L',u0),'Color',colors(j,:),'FontName',ff,'FontSize',11,'HorizontalAlignment','center');
    legend(ax,[p q],{'经典间距','样品最优间距'},'Location','southwest','Box','off','FontSize',11);
    xlabel(ax,xlab); ylabel(ax,'有符号轴向残差  (ppm)');
end
writefig(f,'profiles');

    function fig=newfig(name,w,h)
        fig=figure('Color','w','Visible',visible,'Name',name,'NumberTitle','off',...
            'Position',[60 100 w h],'DefaultAxesFontName',ff,'DefaultTextFontName',ff);
    end
    function a=axisAt(p)
        a=axes(f,'Position',p,'FontName',ff,'FontSize',12,'XColor',ink,'YColor',ink,...
            'GridColor',[.54 .64 .70],'GridAlpha',.26,'LineWidth',.9,'TickDir','out','TickLength',[.011 .011]);
        hold(a,'on'); grid(a,'on'); box(a,'off'); a.Toolbar.Visible='off';
    end
    function heading(a,t)
        text(a,0,1.105,t,'Units','normalized','FontSize',14,'Color',ink,'FontName',ff,'FontWeight','bold');
    end
    function label(a,x,y,t,c)
        text(a,x,y,t,'FontName',ff,'FontSize',12,'FontWeight','bold','Color',c,'BackgroundColor','w');
    end
    function writefig(fig,name)
        drawnow
        exportgraphics(fig,fullfile(out,[name '.png']),'Resolution',230,'BackgroundColor','white');
        % 同时保留可在 MATLAB 中修改的原始图窗。
        savefig(fig,fullfile(out,[name '.fig']),'compact');
        if ~showPlots, close(fig); end
    end
end
