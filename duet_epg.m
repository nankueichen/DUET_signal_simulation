function signal = duet_epg(seq, T1, T2, D)
%DUET_EPG  Steady-state [FISP PSIF] magnitudes for one stationary pool.
% T1 and T2 are in seconds, D in mm^2/s. Both outputs are fractions of M0.
% A signed order k stores the Fourier coefficients of Mx+iMy and Mz.

k = (-seq.maxOrder:seq.maxOrder).';
zero = seq.maxOrder + 1;
nTiming = numel(seq.start);
assert(T1 > 0 && T2 > 0 && D >= 0, 'Check relaxation times and diffusivity.')
assert(seq.maxOrder >= 1 && mod(seq.nTR,nTiming) == 0 && seq.nTR >= nTiming, ...
    'Use at least one complete cycle of gradient timings.')
assert(all(seq.start > seq.TE(1)) && all(seq.start + seq.width < seq.TE(2)) ...
    && seq.TE(2) < seq.TR, 'The model assumes one lobe between the echoes.')

% If u is the accumulated fraction of the lobe area, the order during
% the lobe is k+u. For either symmetric lobe, mean(u) = 1/2.
switch seq.shape
    case 'triangle'
        meanU2 = 23/60;
    case 'rectangle'
        meanU2 = 1/3;
    otherwise
        error('Unknown gradient shape: %s', seq.shape)
end

% Each column corresponds to one lobe timing. Longitudinal orders do
% not shift, so their spatial frequency stays at k*q for the entire TR.
before = seq.start(:).';
after = seq.TR - before - seq.width;
integral = k.^2 * before + seq.width*(k.^2 + k + meanU2) + (k+1).^2 * after;
atten = exp(-D * seq.q^2 * integral);
E1 = exp(-seq.TR/T1);
E2 = exp(-seq.TR/T2);
longitudinal = E1 * exp(-D * seq.TR * (seq.q*k).^2);
echoDecay = exp(-seq.TE/T2);

F = complex(zeros(size(k)));
Z = complex(zeros(size(k)));
Z(zero) = 1;
c = cosd(seq.flip_deg);
s = sind(seq.flip_deg);
echoes = zeros(nTiming,2);

for tr = 1:seq.nTR
    j = mod(tr-1,nTiming) + 1;

    % Instantaneous RF rotation about x. The partner of F(k) is conj(F(-k)).
    partner = conj(flipud(F));
    Fplus = (1+c)/2 * F + (1-c)/2 * partner - 1i*s * Z;
    Zplus = -0.5i*s * (F-partner) + c * Z;

    % Only the final timing cycle contributes to the reported magnitudes.
    % PSIF reaches order zero during the lobe. The rest of that TR adds
    % no diffusion attenuation to this pathway.
    if tr > seq.nTR - nTiming
        fisp = Fplus(zero);
        psif = Fplus(zero-1) * atten(zero-1,j);
        echoes(j,:) = abs([fisp psif]) .* echoDecay;
    end

    % Advance from just after the RF pulse to just before the next one.
    F(2:end) = E2 * Fplus(1:end-1) .* atten(1:end-1,j);
    F(1) = 0;
    Z = Zplus .* longitudinal;
    Z(zero) = Z(zero) + (1 - E1);
end

signal = mean(echoes,1);
end
