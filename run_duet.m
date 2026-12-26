function [structural, dynamic, sweep] = run_duet(outputFolder)
%RUN_DUET  Reproduce the DUET simulations in Supporting Information 1 and 2.
% Run from this folder with
%   [structural, dynamic, sweep] = run_duet;
% An optional folder argument sets the destination for the tables and plots.

if nargin == 0
    outputFolder = fullfile(fileparts(mfilename('fullpath')), 'results');
end
if ~isfolder(outputFolder)
    mkdir(outputFolder)
end
[pools, s, d] = duet_inputs();

% Each call returns two magnitudes per unit equilibrium magnetization.
n = height(pools);
S = zeros(n,2);
S0 = zeros(n,2);
Y = zeros(n,2);
for i = 1:n
    T1 = pools.T1_ms(i) / 1000;
    T2 = pools.T2_ms(i) / 1000;
    D = pools.D_mm2_s(i);
    S(i,:)  = duet_epg(s, T1, T2, D);
    S0(i,:) = duet_epg(s, T1, T2, 0);
    Y(i,:)  = duet_epg(d, T1, T2, D);
end

% Proton density cancels in PSIF/FISP. It matters when comparing two
% tissues within an echo, as in Figure 2B. Use the CSF in that same echo.
structural = echo_table(pools, S);
weighted = S .* pools.relative_PD;
relative = 100 * weighted ./ weighted(pools.pool == "CSF",:);
structural.FISP_pct_CSF = relative(:,1);
structural.PSIF_pct_CSF = relative(:,2);
structural.ratio_no_diffusion = S0(:,2) ./ S0(:,1);

dynamic = echo_table(pools(:,1:4), Y);
dynamic.retained_pct = 100 * dynamic.PSIF_over_FISP;

% Figure S1B varies only T2. The reference T1 is fixed at 1.75 s.
T2_ms = (40:2:250).';
T1_ms = repmat(1750, size(T2_ms));
D_mm2_s = repmat(0.0013, size(T2_ms));
PSIF_pct_M0 = zeros(size(T2_ms));
for i = 1:numel(T2_ms)
    echo = duet_epg(d, T1_ms(i)/1000, T2_ms(i)/1000, D_mm2_s(i));
    PSIF_pct_M0(i) = 100 * echo(2);
end
sweep = table(T1_ms,T2_ms,D_mm2_s,PSIF_pct_M0);

writetable(structural, fullfile(outputFolder,'structural_DUET_EPG.csv'))
writetable(dynamic, fullfile(outputFolder,'dynamic_DUET_EPG.csv'))
writetable(sweep, fullfile(outputFolder,'dynamic_T2_sweep.csv'))
duet_figures(structural, dynamic, sweep, s, d, outputFolder)

disp('Structural DUET  |  Table S1 and Figure 2B')
disp(structural)
disp('Dynamic DUET  |  Table S2')
disp(dynamic)
fprintf('Tables and figures saved in %s\n', outputFolder)
end

function result = echo_table(pools, signal)
result = pools;
result.FISP_pct_M0 = 100 * signal(:,1);
result.PSIF_pct_M0 = 100 * signal(:,2);
result.PSIF_over_FISP = signal(:,2) ./ signal(:,1);
end
