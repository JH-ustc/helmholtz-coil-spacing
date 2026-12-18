function paper_plots(out)
% PAPER_PLOTS  从已有数据绘制图 2 至图 5。仅重绘曲线图时运行 curve_plots。
% 在 plots 文件夹中运行 paper_plots，默认写到 results。也可以传入输出目录。
base=fullfile(fileparts(mfilename('fullpath')),'results');
if nargin==0, out=base; end
if ~isfolder(out), mkdir(out); end
curve_plots(out);
tmp=load(fullfile(base,'simulation.mat'),'S'); S=tmp.S;
ff='SimSun'; hf='SimHei'; en='Times New Roman';
ink=[.06 .08 .10];

% 中心子午面，镜像恢复负轴，统一着色。并非只画轴向分量。
f=newfig('中心区剩余磁场',1230,466);
M=S.map; N=find(M.r<=.30000001,1,'last');
idx=[N:-1:2 1:N]; X=[-flipud(M.r(2:N));M.r(1:N)];
lut=[.96 .98 1;.71 .89 .91;.25 .69 .73;.025 .46 .55;.085 .28 .43;.14 .135 .27];
colormap(f,interp1(linspace(0,1,size(lut,1)),lut,linspace(0,1,256),'pchip'));
Y=asinh(hypot(M.er,M.ez)/500);
mx=ceil(max(Y(idx,idx,:),[],'all')*10)/10;
titles={'圆片最优','经典间距','细棒最优'};
for k=1:3
    ax=axisAt([.081+(k-1)*.280 .175 .244 .644]);
    imagesc(ax,X,X,Y(idx,idx,k)'); set(ax,'YDir','normal','Layer','top','XGrid','off','YGrid','off','Box','on');
    clim(ax,[0,mx]); axis(ax,'image'); xlim(ax,[-.30,.30]); ylim(ax,[-.30,.30]);
    xticks(ax,[-.3 -.15 0 .15 .3]); yticks(ax,[-.3 -.15 0 .15 .3]);
    contour(ax,X,X,Y(idx,idx,k)',asinh([1000 5000]/500),'Color',[.98 .99 1],'LineWidth',1);
    xline(ax,0,':','Color',[.22 .31 .4]); yline(ax,0,':','Color',[.22 .31 .4]);
    xlabel(ax,'横向位置  \fontname{Times New Roman}\itx/R','FontName',ff,'FontSize',16); if k==1, ylabel(ax,'轴向位置  \fontname{Times New Roman}\itz/R','FontName',ff,'FontSize',16); else, yticklabels(ax,{});end
    title(ax,sprintf('%s   \\fontname{Times New Roman}\\itd/R\\rm = %.5f',titles{k},M.s(k)),'FontName',hf,'FontWeight','normal','Color',ink,'FontSize',16);
end
pos=ax.Position;
cb=colorbar(ax,'Location','eastoutside');
ax.Position=pos; cb.Position=[.905 .175 .015 .644]; cb.FontSize=15; cb.FontName=en;
ticks=[0 250 500 1000 2000 5000 10000 20000 40000];
ticks=ticks(asinh(ticks/500)<mx);
cb.Ticks=asinh(ticks/500); cb.TickLabels=cellstr(string(ticks)); cb.Color=ink;
annotation(f,'textbox',[.895 .846 .085 .069],'String','ppm','EdgeColor','none','Color',ink,'FontSize',16,'FontName',en);
writefig(f,'field');

    function fig=newfig(name,w,h)
        fig=figure('Color','w','Visible','off','Name',name,'NumberTitle','off',...
            'Units','points','Position',[20 25 w*.75 h*.75],'DefaultAxesFontName',ff,'DefaultTextFontName',ff);
    end
    function a=axisAt(p)
        a=axes(f,'Position',p,'FontName',en,'FontSize',16,'XColor',ink,'YColor',ink,...
            'GridColor',[.84 .86 .88],'GridAlpha',1,'LineWidth',.9,'TickDir','out','TickLength',[.011 .011]);
        hold(a,'on'); grid(a,'on'); box(a,'off'); a.Toolbar.Visible='off';
    end
    function writefig(fig,name)
        % 为矢量图预留白边，避免导出时裁切文字。
        if strcmp(name,'field'), border=[.006 .008 .988 .902]; else, border=[.006 .008 .988 .984]; end
        annotation(fig,'rectangle',border,'Color','w','LineWidth',.1);
        drawnow
        exportgraphics(fig,fullfile(out,[name '.pdf']),'ContentType','vector','BackgroundColor','white');
        close(fig)
    end
end
