d = fileparts(mfilename('fullpath'));
load(fullfile(d,'results','simulation.mat'),'S');
C=readtable(fullfile(d,'minimax_profiles.csv'),'TextType','string');
C=C(C.method=="integral" & C.s>=.98 & C.s<=1.04,:);
names={'profiles','criteria','spacing'};
for n=1:3
    f=openfig(fullfile(d,'results',[names{n},'.fig']),'invisible');
    ax=findobj(f,'Type','axes');
    assert(length(ax)==2)
    [~,ord]=sort(arrayfun(@(a)a.Position(1),ax));
    ax=ax(ord);
    for j=1:2
        l=findobj(ax(j),'Type','line');
        yy=arrayfun(@(h)h.YData(:),l,'UniformOutput',false);
        if n==1
            for col=2*j:2*j+1
                assert(any(cellfun(@(y)isequal(y,S.profiles{:,col}),yy)))
            end
        elseif n==2
            assert(any(cellfun(@(y)isequal(y,C{:,j+4}),yy)))
        elseif j==1
            for col=1:2
                assert(any(cellfun(@(y)isequal(y,S.scan{:,col+1}/S.results.base_fem_ppm(end-2+col)),yy)))
            end
        else
            for col=1:2
                Q=S.results(col:2:end,:);
                assert(any(cellfun(@(y)isequal(y,100*(Q.s_fem(3:end)-1)),yy)))
                assert(any(cellfun(@(y)isequal(y,100*([1;Q.s_theory2]-1)),yy)))
            end
        end
    end
    close(f)
    disp([names{n},' FIG CHECK OK'])
end
disp('PLOTS CHECKED')
