clc;
clear;
close all;

%% 1. SYSTEM PARAMETERS
N = 64;             % Number of subcarriers / Doppler bins
M = 16;             % Number of time slots / Delay bins
numFrames = 200;    % Number of frames for statistical accuracy
EbN0dB = 0:2:16;    % SNR range vector
doppler_max = 150;  % High Doppler shift in Hz (e.g., fast moving vehicle)
ts = 1e-5;          % Sampling time interval

bitsPerFrame = N * M;
totalBits = bitsPerFrame * numFrames;

%% 2. BER STORAGE
ber_OFDM = zeros(length(EbN0dB),1);
ber_OTFS = zeros(length(EbN0dB),1);

%% 3. MAIN SIMULATION LOOP
for i = 1:length(EbN0dB)
    errors_OFDM = 0;
    errors_OTFS = 0;
    
    % Manual Noise Level Calculation to keep the comparison fair
    snr_lin = 10^(EbN0dB(i)/10);
    noise_std = sqrt(1 / (2 * snr_lin));
    
    for frame = 1:numFrames
        
        %% DATA GENERATION & CONSTELLATION MAPPING
        tx_bits = randi([0 1], bitsPerFrame, 1);
        modData = 2*tx_bits - 1; % BPSK Mapping
        
        % Generate the time-varying fading channel vector for this frame
        t = (0:bitsPerFrame-1)';
        h_channel = (randn(bitsPerFrame,1) + 1j*randn(bitsPerFrame,1))/sqrt(2) .* exp(1j * 2 * pi * doppler_max * t * ts);
        noise = noise_std * (randn(bitsPerFrame,1) + 1j*randn(bitsPerFrame,1));
        
        %% ================================================================
        %% BLOCK 1: OFDM SIMULATION
        %% ================================================================
        x_OFDM_mat = reshape(modData, N, M);
        tx_OFDM_mat = ifft(x_OFDM_mat, N, 1); % IFFT along subcarriers
        tx_OFDM_serial = tx_OFDM_mat(:);
        
        % Pass through Doppler channel and add noise
        faded_OFDM = h_channel .* tx_OFDM_serial;
        rx_OFDM_serial = faded_OFDM + noise;
        
        % OFDM Receiver Processing
        rx_OFDM_mat = reshape(rx_OFDM_serial, N, M);
        fft_OFDM_mat = fft(rx_OFDM_mat, N, 1); % FFT back to data domain
        
        % One-tap equalization (OFDM struggles here because h changes over time)
        h_OFDM_eff = reshape(h_channel, N, M);
        equalized_OFDM = fft_OFDM_mat ./ h_OFDM_eff;
        
        demod_OFDM = real(equalized_OFDM(:)) > 0;
        errors_OFDM = errors_OFDM + sum(tx_bits ~= demod_OFDM);
        
        %% ================================================================
        %% BLOCK 2: OTFS SIMULATION
        %% ================================================================
        x_DD = reshape(modData, N, M); % Grid in Delay-Doppler Domain
        
        % OTFS Modulation (ISFT + Heisenberg Transform)
        x_TF = fft(ifft(x_DD, [], 1), [], 2); 
        tx_OTFS_mat = ifft(x_TF, [], 1);       
        tx_OTFS_serial = tx_OTFS_mat(:);        
        
        % Pass through identical Doppler channel and noise
        faded_OTFS = h_channel .* tx_OTFS_serial;
        rx_OTFS_serial = faded_OTFS + noise;
        
        % OTFS Receiver Processing (Equalization + Wigner + SFT Demod)
        eq_OTFS_serial = rx_OTFS_serial ./ h_channel;
        rx_OTFS_mat = reshape(eq_OTFS_serial, N, M);
        rx_TF = fft(rx_OTFS_mat, [], 1);
        rx_DD = ifft(fft(rx_TF, [], 1), [], 2);
        
        demod_OTFS = real(rx_DD(:)) > 0;
        errors_OTFS = errors_OTFS + sum(tx_bits ~= demod_OTFS);
        
    end
    
    %% 4. COMPUTE TOTAL BER FOR THIS SNR
    ber_OFDM(i) = errors_OFDM / totalBits;
    ber_OTFS(i) = errors_OTFS / totalBits;
end

%% 5. PERFORMANCE PLOT
figure('Color', [1 1 1]);
semilogy(EbN0dB, ber_OFDM, '-ro', 'LineWidth', 2, 'MarkerSize', 6, 'MarkerFaceColor', 'r');
hold on;
semilogy(EbN0dB, ber_OTFS, '-bs', 'LineWidth', 2, 'MarkerSize', 6, 'MarkerFaceColor', 'b');
grid on;

xlabel('E_b/N_0 (dB)', 'FontWeight', 'bold');
ylabel('Bit Error Rate (BER)', 'FontWeight', 'bold');
title('6G Performance Analysis: OTFS vs OFDM under High Doppler Shifts', 'FontSize', 12);
legend('Standard 5G OFDM', '6G OTFS Waveform', 'Location', 'southwest');
