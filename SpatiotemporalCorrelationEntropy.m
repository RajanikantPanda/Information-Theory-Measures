%% ===============================================================
%  Spatiotemporal Correlation Entropy (SCE)
%  Author: Dr. Rajanikant Panda
%  Description: To Computes SCE from multichannel EEG/fMRI/time-series data
%  Higher SCE ? more diverse (less predictable) spatiotemporal correlation patterns ? greater dynamical richness or network variability.
%  Lower SCE ? more stereotyped correlations ? reduced complexity or synchrony dominance.
%  Steps:
%  Step 1: Divide EEG into segments of duration T
%  Step 2: Compute inter-channel correlation in each segment
%  Step 3: Pool correlations across all segments
%  Step 4: Estimate distribution of ?
%  Step 5: Shannon entropy
% ================================================================

% --- Input Example ---
% X: EEG matrix [channels × timepoints]
% fs: sampling frequency (Hz)
% T: segment duration (seconds)

X = EEG.data;       % Replace with your EEG data
fs = 500;           % Sampling frequency
T = 5;              % Window length in seconds

%% --- STEP 1: Segment data into time windows ---
segment_length = T * fs;
num_segments = floor(size(X, 2) / segment_length);
X = X(:, 1:segment_length*num_segments); % truncate to exact multiple
Xn = reshape(X, size(X,1), segment_length, num_segments);

%% --- STEP 2: Compute correlation matrices for each segment ---
corr_mats = zeros(size(X,1), size(X,1), num_segments);

for n = 1:num_segments
    seg = Xn(:,:,n);
    % Pearson correlation between channels
    C = corrcoef(seg');
    corr_mats(:,:,n) = C;
end

%% --- STEP 3: Flatten correlations across time and space ---
% Keep upper triangular elements (unique channel pairs)
num_ch = size(X,1);
idx = find(triu(ones(num_ch), 1));
corr_vals = [];

for n = 1:num_segments
    cvals = corr_mats(:,:,n);
    corr_vals = [corr_vals; cvals(idx)];
end

% corr_vals is a long vector of all correlation coefficients across time and space

%% --- STEP 4: Estimate probability distribution ---
nbins = 50; % adjustable
[counts, edges] = histcounts(corr_vals, nbins, 'Normalization', 'pdf');
p = counts / sum(counts + eps); % normalized probability

%% --- STEP 5: Compute Shannon entropy (in bits) ---
SCE = -nansum(p .* log2(p + eps));

fprintf('\nSpatiotemporal Correlation Entropy (SCE): %.4f bits\n', SCE);

%% --- Optional: Visualize distribution ---
figure;
histogram(corr_vals, nbins, 'Normalization', 'pdf', 'FaceColor', [0.3 0.6 0.9]);
xlabel('Correlation Coefficient (r)');
ylabel('Probability Density');
title(sprintf('Spatiotemporal Correlation Distribution (SCE = %.3f bits)', SCE));
grid on;
