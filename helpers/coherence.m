function [coh] = coherence(signalX, signalY)
% coherence — magnitude-weighted phase coherence between two signals.
%
% Computes magnitude-weighted phase coherence between signalX (EEG, multiple
% trials) and signalY (reference sine wave, single trial) at each time-point.
%
% Inputs:
%   signalX - (timepoints x n_trials) matrix of bandpass-filtered EEG
%   signalY - (1 x timepoints) reference sine wave
%
% Output:
%   coh     - (1 x timepoints) coherence trace

    n = size(signalX, 2);  % number of trials

    % Hilbert transforms
    signalXh = hilbert(signalX);   % (timepoints x n_trials)
    signalYh = hilbert(signalY(:));  % (timepoints x 1)

    % Magnitudes: (n_trials x timepoints) and (1 x timepoints)
    mX = abs(signalXh)';   % (n_trials x timepoints)
    mY = abs(signalYh)';   % (1 x timepoints)

    % Phase differences: (n_trials x timepoints)
    phase_diff = angle(signalXh') - angle(signalYh');

    % Vectorized coherence across all timepoints simultaneously
    complex_prod = mX .* mY .* exp(1i * phase_diff);       % (n_trials x timepoints)
    numerator    = abs(sum(complex_prod, 1) / n).^2;        % (1 x timepoints)
    denominator  = sum(mX.^2 .* mY.^2, 1) / n;             % (1 x timepoints)
    coh          = numerator ./ denominator;                 % (1 x timepoints)

end
