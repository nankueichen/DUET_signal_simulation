function checks = verify_duet()
%VERIFY_DUET  Check the default parameter set against reference simulations.
% Run this after run_duet to compare with the archived Python predictions.

root = fileparts(mfilename('fullpath'));
results = fullfile(root,'results');
reference = fullfile(root,'reference');
[pools,s,d] = duet_inputs();
b = d.q^2 * (d.TR - d.width/3);   % shortest refocused pathway only
assert(abs(b-20) < 0.001,'Check the nominal b value.')

% Match tissue labels and physical inputs before comparing magnitudes.
files = {'structural_DUET_EPG.csv','dynamic_DUET_EPG.csv','dynamic_T2_sweep.csv'};
for i = 1:numel(files)
    name = files{i};
    actual = readtable(fullfile(results,name),'TextType','string');
    expected = readtable(fullfile(reference,name),'TextType','string');
    assert(height(actual) == height(expected),'Wrong row count in %s.',name)
    columns = expected.Properties.VariableNames;
    maxError = 0;
    for j = 1:numel(columns)
        label = columns{j};
        a = actual.(label);
        r = expected.(label);
        if isstring(r)
            assert(isequal(a,r),'Tissue order differs in %s.',name)
        else
            assert(isequal(isnan(a),isnan(r)),'Missing values differ in %s.',label)
            delta = abs(a(~isnan(r)) - r(~isnan(r)));
            assert(all(delta < 1e-9),'Mismatch in %s, column %s.',name,label)
            maxError = max(maxError,max(delta));
        end
    end
    fprintf('%s  |  largest absolute difference from Python %.3g\n', name, maxError)
end

% Check convergence in the original units (fractions of M0).
sFine = s;
sFine.maxOrder = 90;
sFine.nTR = 4096;
dFine = d;
dFine.maxOrder = 80;
dFine.nTR = 2000;
errors = zeros(height(pools),3);
for i = 1:height(pools)
    T1 = pools.T1_ms(i)/1000;
    T2 = pools.T2_ms(i)/1000;
    D = pools.D_mm2_s(i);
    errors(i,1) = max(abs(duet_epg(s,T1,T2,D) - duet_epg(sFine,T1,T2,D)));
    errors(i,2) = max(abs(duet_epg(d,T1,T2,D) - duet_epg(dFine,T1,T2,D)));
    errors(i,3) = max(abs(duet_epg(s,T1,T2,0) - bloch_echoes(s,T1,T2)));
end
assert(all(errors(:,1) < 1e-8),'Structural EPG convergence check failed.')
assert(all(errors(:,2) < 1e-10),'Dynamic EPG convergence check failed.')
assert(all(errors(:,3) < 1e-8),'Diffusion-free Bloch check failed.')
checks = table(pools.pool,errors(:,1),errors(:,2),errors(:,3), ...
    'VariableNames',{'pool','structural_error','dynamic_error','Bloch_error'});
writetable(checks,fullfile(results,'numerical_checks.csv'))
disp(checks)
fprintf('All checks passed. Nominal dynamic b = %.6f s/mm^2.\n', b)
end

function signal = bloch_echoes(seq,T1,T2)
% At D = 0 the gradient only adds a phase. Solve the three-component
% steady-state Bloch equation independently at each phase, then average.
n = 2048;
phi = ((0:n-1)+0.5) * 2*pi/n;
c = cosd(seq.flip_deg);
s = sind(seq.flip_deg);
RF = [1 0 0; 0 c -s; 0 s c];
E1 = exp(-seq.TR/T1);
E2 = exp(-seq.TR/T2);
relax = diag([E2 E2 E1]);
recovery = [0;0;1-E1];
F = complex(zeros(1,n));
for j = 1:n
    a = cos(phi(j));
    b = sin(phi(j));
    phase = [a -b 0; b a 0; 0 0 1];
    beforeRF = (eye(3) - relax * phase * RF) \ recovery;
    afterRF = RF * beforeRF;
    F(j) = afterRF(1) + 1i*afterRF(2);
end
signal = abs([mean(F), mean(F .* exp(1i*phi))]) .* exp(-seq.TE/T2);
end
