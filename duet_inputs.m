function [pools, structural, dynamic] = duet_inputs()
%DUET_INPUTS  Tissue properties and the two acquisitions in Tables S1 and S2.
% Relaxation times in the table are in ms. All sequence times are in s.

pool = ["CSF"; "GM"; "WM"; "arterial_like"; "venous_like"];
T1_ms = [4300; 1331; 832; 1779; 1694];
T2_ms = [2000;   80;  70;  160;   50];
D_mm2_s = 1e-3 * [3.0; 0.8; 0.7; 1.3; 1.3];
relative_PD = [1.000; 0.837; 0.691; NaN; NaN];  % No blood PD was assumed.
pools = table(pool, T1_ms, T2_ms, D_mm2_s, relative_PD);

% The partition lobe moves slightly from one interleave to the next.
offset_us = [0 50 100 140 190 240 280 330 380 430 480 520 570 620 670 710 ...
             760 810 860 900 950 1000 1050 1090 1140 1190 1230 1280 ...
             1330 1380 1430 1470];

structural.flip_deg = 40;
structural.TR = 32e-3;
structural.TE = [8.5 23.5] * 1e-3;      % FISP and PSIF, from the current RF
structural.shape = 'triangle';
structural.start = 14.70e-3 + offset_us * 1e-6;
structural.width = 0.90e-3;
structural.q = 2*pi * 0.85152;         % rad/mm
structural.maxOrder = 60;
structural.nTR = 2048;

% Replace the through-plane trapezoid by an equal-area rectangle.
gamma = 2*pi * 42.576e6;               % rad/s/T
gradient = 3.76968354e-3;             % T/m
dynamic.flip_deg = 40;
dynamic.TR = 200e-3;
dynamic.TE = [30 170] * 1e-3;
dynamic.shape = 'rectangle';
dynamic.width = 10e-3;
dynamic.start = 100e-3 - dynamic.width/2;
dynamic.q = gamma * gradient * dynamic.width / 1000;
dynamic.maxOrder = 40;
dynamic.nTR = 1000;
end
