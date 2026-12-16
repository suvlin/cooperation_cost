function plot_basin(matfile)
% ======================================================================
%  ROBUST basin plotter — reads the Julia .mat, VALIDATES it, and only
%  then plots. Designed to fail loudly instead of drawing a wrong figure.
%
%  This supersedes plot_basin_v2/v3/v4. It adapts to whatever the file
%  actually contains (4 or 5 outcome classes) and never silently drops a
%  column — the exact bug that produced the white gap in your last figure
%  (an older 4-class plotting call was run against 5-class v4 data, so the
%  fifth column's share rendered as empty white space).
%
%  Usage:  plot_basin('basin_results.mat')
% ======================================================================

if nargin < 1, matfile = 'basin_k0.00.mat'; end
assert(isfile(matfile), 'File not found: %s', matfile);
S = load(matfile);

% ---- required fields ----------------------------------------------
need = {'n_range','frac'};
for k = 1:numel(need)
    assert(isfield(S,need{k}), 'Missing field "%s" in %s', need{k}, matfile);
end

N    = S.n_range(:);
frac = S.frac;

% ---- orient frac so rows = N, cols = classes ----------------------
if size(frac,1) ~= numel(N) && size(frac,2) == numel(N)
    frac = frac.';                     % MAT.jl transpose mismatch guard
end
assert(size(frac,1) == numel(N), ...
    'frac has %d rows but N has %d points — shape mismatch.', size(frac,1), numel(N));

nClass = size(frac,2);
fprintf('Loaded %s : %d N-points, %d outcome classes\n', matfile, numel(N), nClass);

% ---- integrity: fractions must sum to 1 ---------------------------
rowsum = sum(frac,2);
resid  = max(abs(rowsum - 1));
fprintf('max |sum(frac,2) - 1| = %.3e\n', resid);
if resid > 1e-8
    warning(['Class fractions do NOT sum to 1 (resid %.2e). This is a ' ...
        'CLASSIFIER problem in the data, not a plotting one. ' ...
        'Fix the sweep before trusting this figure.'], resid);
end

% ---- labels & colours, adapting to class count --------------------
% Canonical v4 order in the DATA columns:
%   1 Oscillatory | 2 TotalExtinction | 3 PreyOnly x_K<=1 |
%   4 PreyOnly x_K>1 | 5 Coexistence
if isfield(S,'labels') && numel(S.labels) == nClass
    rawlab = cellstr(string(S.labels));
else
    rawlab = default_labels(nClass);
end

% Okabe-Ito palette, indexed to the DATA column meaning
col5 = [0.835 0.369 0.000;   % 1 OSC   vermillion
        0.851 0.851 0.851;   % 2 EXT   grey
        0.337 0.706 0.914;   % 3 AX_LO sky blue
        0.000 0.447 0.698;   % 4 AX_HI deep blue
        0.000 0.620 0.451];  % 5 COEX  bluish green
if isfield(S,'colors') && all(size(S.colors) == [nClass 3])
    coldata = S.colors;
else
    coldata = col5(1:nClass,:);
end

% ---- stack order: extinction at base, then axial(s), coex, cycles --
% Build from whatever classes exist, in a sensible visual order.
switch nClass
    case 5, order = [2 3 4 5 1];
    case 4, order = [2 3 4 1];         % legacy: single axial class
    otherwise, order = 1:nClass;
end
prettylab = pretty_labels(rawlab);

% ---- FIG 1 : full range -------------------------------------------
draw_panel(N, frac, order, coldata, prettylab, S, [min(N) max(N)], ...
    panel_title(S), true);

% ---- FIG 2 : zoom on fold -> homoclinic (if landmarks present) -----
if isfield(S,'N_folds') && ~isempty(S.N_folds) && isfield(S,'N_hom') && ~isnan(S.N_hom)
    lo = S.N_folds(end); hi = S.N_hom; pad = max(0.25*(hi-lo), 1e-3);
    draw_panel(N, frac, order, coldata, prettylab, S, [lo-pad hi+pad], ...
        'Zoom: fold $\rightarrow$ homoclinic', true);
end

% ---- FIG 3 : persistence ------------------------------------------
if isfield(S,'persistence')
    P = S.persistence(:);
else
    % reconstruct from the extinction column (class 2 in canonical order)
    extcol = find_class(rawlab, 'extinct', 2);
    P = 1 - frac(:,extcol);
end
figure('Color','w','Position',[100 100 820 450]);
area(N, 100*P, 'FaceColor',[0 0.62 0.451], 'FaceAlpha',0.20, 'EdgeColor','none');
hold on;
plot(N, 100*P, '-', 'Color',[0 0.447 0.698], 'LineWidth',2.2);
xlabel('Cooperative intensity  $N$','Interpreter','latex','FontSize',13);
ylabel('Prey persistence probability (\%)','Interpreter','latex','FontSize',13);
title('Basin-stability estimate of prey persistence','Interpreter','latex','FontSize',14);
ylim([0 100]); xlim([min(N) max(N)]);
set(gca,'Layer','top','TickDir','out','Box','off','FontSize',11); hold off;

% ---- printed summary ----------------------------------------------
if isfield(S,'area_share_pct')
    fprintf('\nArea share (%%):\n');
    for k = 1:numel(S.area_share_pct)
        fprintf('   %-22s %6.2f\n', rawlab{k}, S.area_share_pct(k));
    end
end
if isfield(S,'mean_persistence_pct')
    fprintf('\n   Mean prey persistence : %6.2f %%\n', S.mean_persistence_pct);
    fprintf('   Mean prey extinction  : %6.2f %%\n', 100 - S.mean_persistence_pct);
end
print_landmarks(S);
end

% ======================================================================
function draw_panel(N, frac, order, coldata, lab, S, xl, ttl, showland)
figure('Color','w','Position',[100 100 960 540]);
h = area(N, 100*frac(:,order), 'LineWidth',0.5, 'EdgeColor',[1 1 1]);
for k = 1:numel(h), h(k).FaceColor = coldata(order(k),:); end
xlabel('Cooperative intensity  $N$','Interpreter','latex','FontSize',13);
ylabel('Basin share (\%)','Interpreter','latex','FontSize',13);
title(ttl,'Interpreter','latex','FontSize',14);
legend(lab(order),'Interpreter','latex','Location','eastoutside', ...
       'Box','off','FontSize',10);
ylim([0 100]); xlim(xl);
set(gca,'Layer','top','TickDir','out','Box','off','FontSize',11);
if showland, hold on; overlay_landmarks(S); hold off; end
end

% ======================================================================
function overlay_landmarks(S)
if isfield(S,'N_folds')
    for f = S.N_folds(:)'
        xline(f,'k--','LineWidth',1.0,'HandleVisibility','off');
    end
end
if isfield(S,'N_TC')  && ~isnan(S.N_TC),  xline(S.N_TC ,'k-.','LineWidth',1.0,'HandleVisibility','off'); end
if isfield(S,'N_H')   && ~isnan(S.N_H),   xline(S.N_H  ,'k:' ,'LineWidth',1.4,'HandleVisibility','off'); end
if isfield(S,'N_hom') && ~isnan(S.N_hom), xline(S.N_hom,'k-' ,'LineWidth',1.4,'HandleVisibility','off'); end
end

% ======================================================================
function print_landmarks(S)
fprintf('\nLandmarks\n');
if isfield(S,'N_folds')
    for k = 1:numel(S.N_folds), fprintf('   N_F%d  = %.6f\n', k, S.N_folds(k)); end
end
if isfield(S,'N_TC')  && ~isnan(S.N_TC),  fprintf('   N_TC  = %.6f\n', S.N_TC);  end
if isfield(S,'N_H')   && ~isnan(S.N_H),   fprintf('   N_H   = %.6f\n', S.N_H);   end
if isfield(S,'N_hom') && ~isnan(S.N_hom), fprintf('   N_hom = %.6f\n', S.N_hom); end
if isfield(S,'N_H') && isfield(S,'N_hom') && ~isnan(S.N_H) && ~isnan(S.N_hom)
    fprintf('   oscillatory window width = %.6f\n', S.N_hom - S.N_H);
end
end

% ======================================================================
function t = panel_title(S)
if isfield(S,'params') && numel(S.params) >= 6
    t = sprintf('Basin composition ($d=%.2f$, $m=%.2f$)', S.params(5), S.params(6));
else
    t = 'Basin composition';
end
end

% ======================================================================
function lab = default_labels(n)
if n == 5
    lab = {'Oscillatory','TotalExtinction','PreyOnly_xK_le_1', ...
           'PreyOnly_xK_gt_1','Coexistence'};
elseif n == 4
    lab = {'Oscillatory','TotalExtinction','PreyOnly','Coexistence'};
else
    lab = arrayfun(@(k) sprintf('class%d',k), 1:n, 'UniformOutput', false);
end
end

% ======================================================================
function pl = pretty_labels(raw)
% Map raw Julia labels to LaTeX-friendly legend text.
pl = cell(size(raw));
for k = 1:numel(raw)
    s = lower(raw{k});
    if contains(s,'oscill'),                       pl{k} = 'Oscillatory';
    elseif contains(s,'totalext') || strcmp(s,'totalextinction'), pl{k} = 'Total extinction';
    elseif contains(s,'le_1') || contains(s,'lown') || contains(s,'xk_le'), pl{k} = 'Prey only, $x_K \leq 1$';
    elseif contains(s,'gt_1') || contains(s,'highn') || contains(s,'xk_gt'), pl{k} = 'Prey only, $x_K > 1$';
    elseif contains(s,'preyonly') || contains(s,'axial'), pl{k} = 'Prey only (axial)';
    elseif contains(s,'coex'),                     pl{k} = 'Coexistence';
    else,                                          pl{k} = strrep(raw{k},'_','\_');
    end
end
end

% ======================================================================
function idx = find_class(raw, key, fallback)
idx = fallback;
for k = 1:numel(raw)
    if contains(lower(raw{k}), key), idx = k; return; end
end
end
