clc;
clear;
close all;

%% 1. PARAMETERS
N = 64;          % Number of Doppler bins (rows)
M = 16;          % Number of Delay bins (columns)
numFrames = 100; % Number of OTFS frames to simulate
EbN0dB = 0:2:20;
doppler_max = 100; % Max Doppler frequency in Hz

% Total bits = bits per symbol (1 for BPSK) * N * M * numFrames
bitsPerFrame = N * M;
totalBits = bitsPerFrame * numFrames;

%% 2. BER STORAGE
ber_OTFS = zeros(length(EbN0dB),1);

%% 3. MAIN SNR LOOP
for i = 1:length(EbN0dB)
    total_bit_errors = 0;

    % Loop over multiple frames to get a statistically stable BER curve
    for frame = 1:numFrames

        %% RANDOM DATA & BPSK MODULATION PER FRAME
        tx_bits = randi([0 1], bitsPerFrame, 1);
        modData = 2*tx_bits - 1; % BPSK: 0 -> -1, 1 -> 1

        % Place symbols onto the 2D Delay-Doppler grid (N x M)
        x_DD = reshape(modData, N, M);

        %% OTFS MODULATION (ISFT)
        % Inverse FFT along columns (Delay), Forward FFT along rows (Doppler)
        x_TF = fft(ifft(x_DD, [], 1), [], 2); 

        % Heisenberg Transform (Transform Time-Frequency grid to Time Domain signal)
        tx_signal = ifft(x_TF, [], 1); 
        tx_sig_serial = tx_signal(:); % Flatten to transmit over the air

        %% TIME-VARYING RAYLEIGH FADING CHANNEL WITH DOPPLER
        % Generate a time vector for the serialized signal
        t = (0:length(tx_sig_serial)-1)';
        ts = 1e-5; % Sampling time interval

        % Model a time-varying complex channel coefficient driven by Doppler shift
        h_t = (randn + 1j*randn)/sqrt(2) .* exp(1j * 2 * pi * doppler_max * t * ts);
        fadedSignal = h_t .* tx_sig_serial;

        %% AWGN ADDITION
        rx_sig_serial = awgn(fadedSignal, EbN0dB(i), 'measured');

        %% RECEIVER SIDE
        % Equalization in the Time Domain (Zero-Forcing to remove channel effect)
        equalized_serial = rx_sig_serial ./ h_t;

        % Wigner Transform (Reshape back to Time-Frequency Matrix)
        rx_signal_matrix = reshape(equalized_serial, N, M);
        rx_TF = fft(rx_signal_matrix, [], 1);

        %% INVERSE OTFS (SFT)
        % Forward FFT along columns, Inverse FFT along rows
        rx_DD = ifft(fft(rx_TF, [], 1), [], 2);

        %% SERIALIZATION & DEMODULATION
        rx_symbols = rx_DD(:);
        demodData = real(rx_symbols) > 0; % Decision boundary for BPSK

        %% ACCUMULATE ERRORS
        total_bit_errors = total_bit_errors + sum(tx_bits ~= demodData);
    end

    %% COMPUTE BER FOR CURRENT SNR
    ber_OTFS(i) = total_bit_errors / totalBits;
end

%% 4. BER PLOT VISUALIZATION
figure('Color', [1 1 1]);
semilogy(EbN0dB, ber_OTFS, '-bo', 'LineWidth', 2, 'MarkerFaceColor', 'b');
grid on;
xlabel('E_b/N_0 (dB)', 'FontWeight', 'bold');
ylabel('Bit Error Rate (BER)', 'FontWeight', 'bold');
title( 'OTFS Performance under High Doppler Shift', 'FontSize', 12);
legend('OTFS (BPSK)', 'Location', 'southwest');
