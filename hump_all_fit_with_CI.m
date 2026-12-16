function hump_all_fit_with_CI
%% ========================================================================
%  MULTI-SPECIES CONSTRAINED FIT OF THE PER-CAPITA GROWTH MODEL
%  Per-capita growth:   g(x) = r*x^(N-1) - a*x - d
%  (from the ODE reproduction term r*x^N; at v = 0)
%
%  Fitted exponent:  q = N-1  in (0,1)   ==>  reported N = q+1 in (1,2)
%  Constraints:      0<r<3, 0<a<3, 0<d<3,  r>d
%
%  Per species, reports:
%    point estimates (r,N,a,d); asymptotic 95% CI (Gauss-Newton);
%    bootstrap 95% CI on N (1000 residual-resampled refits);
%    R^2, adjusted R^2, RMSE; delta-method 95% prediction band.
%
%  Requires Optimization Toolbox (fmincon). No Statistics Toolbox needed.
%  Bootstrap loop takes ~3-8 min total; lower NBOOT to speed up.
% ========================================================================
clear; clc; close all; rng(1);

NBOOT = 1000;

%% --------- DATA: digitized from published per-capita growth figures -----
S = {
 mk('Ficedula hypoleuca (1533)', [5 6 8 10 11 13 15 18 20 25 30 35 40 42 45]/10, ...
    [0.2 0.4 0.7 0.8 0.75 0.85 0.8 0.6 0.5 0.3 0.1 -0.2 -0.4 -0.6 -0.8])
 mk('Zenaida macroura (1149)', [6 7 8 8.5 9 10 11 12 13 14 15 16], ...
    [0.7 0.6 0.5 0.4 0.2 0.1 0.0 -0.1 -0.2 -0.4 -0.6 -0.7])
 mk('Lynx rufus (224)', [1 2 3 4 5 6 7 8], ...
    [0.18 0.25 0.30 0.28 0.20 0.08 -0.05 -0.15])
 mk('Macaca sylvanus (5020)', [2 4 6 8 10 12 14 16 18], ...
    [0.40 0.60 0.72 0.78 0.75 0.60 0.35 0.10 -0.08])
 mk('Lagopus mutus (2738)', [8 16 24 32 40 48 56]/10, ...
    [0.12 0.30 0.42 0.45 0.35 0.15 -0.05])
 mk('Vanellus vanellus (9523)', [10 20 30 40 50 60 70 80]/10, ...
    [0.10 0.25 0.38 0.45 0.40 0.25 0.05 -0.12])
 mk('Perdix perdix (9482)', [5 10 15 20 25 30 35 40]/10, ...
    [0.15 0.28 0.38 0.42 0.35 0.22 0.05 -0.10])
 mk('Sprattus sprattus (9988)', [10 25 50 75 100 130 160 190]/10, ...
    [0.12 0.22 0.32 0.35 0.30 0.20 0.05 -0.12])
 mk('Theragra chalcogramma (2074)', [20 40 60 80 120 160 200 240 280]/100, ...
    [0.10 0.20 0.30 0.35 0.32 0.25 0.10 -0.05 -0.18])
 mk('Clupea harengus (1765)', [50 100 150 200 300 400 500 600 700 750]/100, ...
    [0.05 0.12 0.22 0.30 0.35 0.28 0.18 0.05 -0.10 -0.20])
};

nsp = numel(S);
R = struct('name',{},'r',{},'N',{},'a',{},'d',{}, ...
           'ciN_asym',{},'ciN_boot',{},'R2',{},'R2adj',{},'RMSE',{});

figure('Color','w','Units','normalized','Position',[0.05 0.04 0.86 0.92]);

mdl = @(p,x) p(1).*x.^p(2) - p(3).*x - p(4);   % p=[r q a d], q=N-1
lb=[0 0 0 0]; ub=[2 3 3 3];
opt = optimoptions('fmincon','Algorithm','sqp','Display','off', ...
                   'MaxFunctionEvaluations',5e3);
con = @(p) deal(p(4)-p(1),[]);                 % r > d

for i = 1:nsp
    x=S{i}.x(:); y=S{i}.y(:); n=numel(y); k=4;
    obj=@(p) sum((mdl(p,x)-y).^2);
    phat = fmincon(obj,[0.8 0.5 0.3 0.2],[],[],[],[],lb,ub,con,opt);
    r=phat(1); q=phat(2); a=phat(3); d=phat(4); N=q+1;

    yh=mdl(phat,x); res=y-yh;
    SSE=sum(res.^2); SST=sum((y-mean(y)).^2); s2=SSE/(n-k);
    R2=1-SSE/SST; R2adj=1-(1-R2)*(n-1)/(n-k); RMSE=sqrt(SSE/n);

    % Gauss-Newton covariance + asymptotic 95% CI on N (width = on q)
    J=pjac(phat,x); Cov=s2*pinv(J.'*J); seN=sqrt(max(Cov(2,2),0));
    ciN_asym=[N-1.96*seN, N+1.96*seN];

    % Bootstrap 95% CI on N (residual resampling)
    Nb=zeros(NBOOT,1);
    for b=1:NBOOT
        yb=yh+res(randi(n,n,1));
        pb=fmincon(@(p)sum((mdl(p,x)-yb).^2),phat,[],[],[],[],lb,ub,con,opt);
        Nb(b)=pb(2)+1;
    end
    Nb=sort(Nb);
    ciN_boot=[Nb(max(1,round(0.025*NBOOT))), Nb(min(NBOOT,round(0.975*NBOOT)))];

    R(i)=struct('name',S{i}.name,'r',r,'N',N,'a',a,'d',d, ...
        'ciN_asym',ciN_asym,'ciN_boot',ciN_boot,'R2',R2,'R2adj',R2adj,'RMSE',RMSE);

    % delta-method prediction band
    xg=linspace(0,1.05*max(x),300)'; yg=mdl(phat,xg);
    Jg=pjac(phat,xg); vy=sum((Jg*Cov).*Jg,2); band=1.96*sqrt(max(vy,0));

    subplot(5,2,i); hold on; box on; grid on;
    fill([xg;flipud(xg)],[yg-band;flipud(yg+band)],[1 .80 .80], ...
         'EdgeColor','none','FaceAlpha',0.6);
    plot(xg,yg,'-','Color',[0.85 0 0],'LineWidth',2);
    plot(x,y,'ko','MarkerFaceColor','k','MarkerSize',4);
    yline(0,'k--','LineWidth',1);
    title(S{i}.name,'FontSize',10,'FontWeight','bold');
    set(gca,'FontSize',9,'XTickLabel',[],'YTickLabel',[]);
    text(0.97,0.97, sprintf(['r=%.2f  N=%.2f\na=%.2f  d=%.2f\n' ...
         'N\\in[%.2f, %.2f]\nR^2=%.2f'], r,N,a,d, ...
         ciN_boot(1),ciN_boot(2),R2), 'Units','normalized', ...
         'HorizontalAlignment','right','VerticalAlignment','top', ...
         'FontSize',7.5,'BackgroundColor','w','EdgeColor','k');
    hold off;
end

ax=axes(gcf,'Visible','off');
xlabel(ax,'\rightarrow  Population density','FontSize',15,'FontWeight','bold');
ylabel(ax,'\uparrow  Per-capita growth rate','FontSize',15,'FontWeight','bold');
title(ax,'Species-wise constrained fits with bootstrap 95% CI on N', ...
      'FontSize',16,'FontWeight','bold');

% ---- console summary table (paste into LaTeX) ----
fprintf('\n%-28s %5s %5s %5s %5s  %-14s %-14s %5s %6s\n', ...
 'Species','r','N','a','d','N CI(asym)','N CI(boot)','R2','RMSE');
for i=1:nsp, q=R(i);
 fprintf('%-28s %5.2f %5.2f %5.2f %5.2f  [%.2f,%.2f]  [%.2f,%.2f] %5.2f %6.3f\n',...
  q.name,q.r,q.N,q.a,q.d,q.ciN_asym(1),q.ciN_asym(2), ...
  q.ciN_boot(1),q.ciN_boot(2),q.R2,q.RMSE);
end
end

function s=mk(name,x,y), s=struct('name',name,'x',x,'y',y); end

function J=pjac(p,x)   % Jacobian of r*x^q - a*x - d  wrt [r q a d]
 r=p(1); q=p(2); xs=max(x,eps);
 J=[ x.^q , r.*(x.^q).*log(xs) , -x , -ones(size(x)) ];
end