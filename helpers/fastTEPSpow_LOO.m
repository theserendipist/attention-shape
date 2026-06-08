function [PhaseSimilarity, instantaneous_phase] = fastTEPSpow_LOO(filtered_eeg, doLOO, usePowerWeighting)
% Calculates instantaneous phase similarity between each trial and the
% cross-trial average phase (calculated by excluding the current trial)
% at each time point.
%
% Inputs:
%   filtered_eeg       - Bandpass filtered EEG data (Ntrials x Ntimepoints).
%                        Assumed to be narrowband around a frequency of interest
%                        for meaningful Hilbert phase interpretation.
%   doLOO              - Logical flag for leave-one-out analysis
%   usePowerWeighting  - (Optional) Logical flag to use power-weighted average phase.
%                        Default: false (unweighted)
%
% Outputs:
%   PhaseSimilarity - Matrix (Ntrials x Ntimepoints) where each element
%                     represents the similarity of that trial's phase to the
%                     leave-one-out average phase at that specific time point.
%   instantaneous_phase - Matrix (Ntrials x Ntimepoints) containing the
%                         Hilbert instantaneous phase angle (radians) for
%                         each trial at each time point.

% Handle optional input
if nargin < 3
    usePowerWeighting = false;
end

[Ntrials, L] = size(filtered_eeg);

% --- Calculate Analytic Signal & Instantaneous Phase ---
% Hilbert transform works column-wise, so transpose EEG data
analytic_signal = hilbert(filtered_eeg').';

% Calculate instantaneous phase for each trial [-pi, pi]
instantaneous_phase = angle(analytic_signal);

% Convert all phases to complex unit vectors once
complex_vectors = exp(1i * instantaneous_phase);

if usePowerWeighting
    % Calculate instantaneous amplitude (power)
    instantaneous_amplitude = abs(analytic_signal);
    
    % Weight complex vectors by amplitude
    weighted_complex_vectors = instantaneous_amplitude .* complex_vectors;
end

if doLOO
    % --- Vectorized Leave-One-Out Calculation ---
    if usePowerWeighting
        % Power-weighted LOO
        sum_weighted_vectors = sum(weighted_complex_vectors, 1);
        sum_weights = sum(instantaneous_amplitude, 1);
        
        % For each trial, subtract its contribution
        loo_sum_weighted = sum_weighted_vectors - weighted_complex_vectors;
        loo_sum_weights = sum_weights - instantaneous_amplitude;
        
        % Compute weighted mean (avoid division by zero)
        mean_complex_vector_loo = loo_sum_weighted ./ max(loo_sum_weights, eps);
    else
        % Unweighted LOO
        % Sum of all complex vectors across trials (1 x L)
        sum_complex_vectors = sum(complex_vectors, 1);
        
        % For each trial, subtract its contribution and compute mean
        % Broadcasting: sum_complex_vectors (1 x L) - complex_vectors (Ntrials x L)
        % Result: (Ntrials x L)
        loo_sum = sum_complex_vectors - complex_vectors;
        
        % Divide by (Ntrials - 1) to get LOO mean
        mean_complex_vector_loo = loo_sum / (Ntrials - 1);
    end
    
    % Get LOO average phase for all trials at once
    AveragePhase = angle(mean_complex_vector_loo);
    
    % Calculate phase difference
    delta_phase = instantaneous_phase - AveragePhase;
    
    % Phase similarity metric
    PhaseSimilarity = cos(delta_phase);
    
else
    % --- Non-LOO Calculation ---
    if usePowerWeighting
        % Power-weighted average
        sum_weighted_vectors = sum(weighted_complex_vectors, 1);
        sum_weights = sum(instantaneous_amplitude, 1);
        mean_complex_vector = sum_weighted_vectors ./ sum_weights;
    else
        % Unweighted average
        % Average complex vectors across trials for each time point
        mean_complex_vector = mean(complex_vectors, 1);
    end
    
    % The angle of the mean complex vector is the circular average phase
    average_phase_ts = angle(mean_complex_vector);
    
    % Replicate for output consistency (same average phase for all trials)
    AveragePhase = repmat(average_phase_ts, Ntrials, 1);
    
    % Calculate phase difference
    delta_phase = instantaneous_phase - average_phase_ts;
    
    % Phase similarity metric
    PhaseSimilarity = cos(delta_phase);
end

end