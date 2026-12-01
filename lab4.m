clc; clear; close all;
rng(42);
fprintf('ЛАБОРАТОРНАЯ РАБОТА: Исследование PAPR и методов его снижения\n\n');

L_os = 4;                  % Коэффициент передискретизации (x4)
Nfft_base = 2048;          % Базовый размер IFFT
Nfft_os = Nfft_base * L_os;% Размер IFFT с передискретизацией (8192)
M_qam = 16;                % Модуляция 16-QAM

%% ПУНКТ 1. Исследование зависимости CCDF пик-фактора от кол-ва поднесущих

fprintf('[Пункт 1/5] Исследование зависимости CCDF от числа активных поднесущих...\n');

N_sub_list_p1 = [64, 128, 256, 512, 1024, 2048];
N_OFDM_sym_p1 = 5000;
x_grid_p1 = 0:0.1:14;
f_ccdf_p1 = zeros(length(N_sub_list_p1), length(x_grid_p1));

batch_size_p1 = 1000;
for m = 1:length(N_sub_list_p1)
    curr_N_sub = N_sub_list_p1(m);
    start_idx = Nfft_os/2 - curr_N_sub/2 + 1;
    idx_range = start_idx : (start_idx + curr_N_sub - 1);
    idx_unsh = mod((idx_range - 1) - Nfft_os/2, Nfft_os) + 1;

    papr_sym_dB = zeros(N_OFDM_sym_p1, 1);
    for b = 1:batch_size_p1:N_OFDM_sym_p1
        e = min(b + batch_size_p1 - 1, N_OFDM_sym_p1);
        nb = e - b + 1;

        data_idx = randi([0 M_qam-1], curr_N_sub, nb);
        mod_data = qammod(data_idx, M_qam, 'UnitAveragePower', true);

        frame_f = zeros(Nfft_os, nb);
        frame_f(idx_unsh, :) = mod_data;
        tx_signal = ifft(frame_f, Nfft_os, 1);

        % PAPR считается отдельно для каждого OFDM-символа
        pwr = abs(tx_signal).^2;
        papr_sym_dB(b:e) = 10 * log10(max(pwr, [], 1) ./ mean(pwr, 1));
    end

    f_ccdf_p1(m, :) = mean(papr_sym_dB > x_grid_p1, 1);
end

figure('Color', 'w', 'Name', 'Пункт 1: CCDF от числа поднесущих');
colors_p1 = lines(length(N_sub_list_p1));
hold on;
for m = 1:length(N_sub_list_p1)
    y_data = f_ccdf_p1(m, :);
    mask = y_data > 0;
    semilogy(x_grid_p1(mask), y_data(mask), 'LineWidth', 1.8, 'Color', colors_p1(m,:), ...
        'DisplayName', sprintf('N_{data} = %d', N_sub_list_p1(m)));
end
hold off;
set(gca, 'YScale', 'log', 'Color', 'w', 'FontSize', 10);
grid on; box on;
xlim([0 14]);
ylim([1/N_OFDM_sym_p1 1]);
xlabel('PAPR, дБ');
ylabel('CCDF = P(PAPR > PAPR_0)');
title('Зависимость CCDF пик-фактора от числа активных поднесущих');
legend('show', 'Location', 'southwest');


%% ПУНКТ 2. Исследование влияния жёсткого ограничения (Clipping) на CCDF, PSD и BER

fprintf('[Пункт 2/5] Исследование влияния Clipping (Без ограничения, 8, 6, 4 дБ)...\n');

N_sub_p2 = 1024;
CP_p2 = 128;
CR_dB_list_p2 = [Inf, 8, 6, 4];
EbNo_dB_p2 = 0:2:18;
N_sym_stat_p2 = 5000;
N_sym_ber_p2 = 3000;
x_grid_p2 = 0:0.1:14;

idx_active_p2 = Nfft_os/2 - N_sub_p2/2 + 1 : Nfft_os/2 + N_sub_p2/2;
idx_unsh_p2 = mod((idx_active_p2 - 1) - Nfft_os/2, Nfft_os) + 1;

bits_stat_p2 = randi([0 1], log2(M_qam)*N_sub_p2*N_sym_stat_p2, 1);
data_stat_p2 = reshape(qammod(bits_stat_p2, M_qam, 'InputType', 'bit', 'UnitAveragePower', true), N_sub_p2, N_sym_stat_p2);

bits_ber_p2 = randi([0 1], log2(M_qam)*N_sub_p2*N_sym_ber_p2, 1);
data_ber_p2 = reshape(qammod(bits_ber_p2, M_qam, 'InputType', 'bit', 'UnitAveragePower', true), N_sub_p2, N_sym_ber_p2);

% Оценка среднеквадратического уровня (RMS) неискажённого сигнала
frame_tmp = zeros(Nfft_os, 1000);
frame_tmp(idx_unsh_p2, :) = data_stat_p2(:, 1:1000);
sigma_p2 = std(reshape(ifft(frame_tmp, Nfft_os, 1) * L_os, [], 1));
clear frame_tmp;

results_ccdf_p2 = zeros(length(CR_dB_list_p2), length(x_grid_p2));
results_psd_p2 = cell(length(CR_dB_list_p2), 1);
results_ber_p2 = zeros(length(EbNo_dB_p2), length(CR_dB_list_p2));

win_p2 = hamming(Nfft_os);
batch_size_p2 = 1000;

for i = 1:length(CR_dB_list_p2)
    cr_val = CR_dB_list_p2(i);
    if isinf(cr_val)
        threshold = Inf;
    else
        threshold = 10^(cr_val/20) * sigma_p2;
    end

    % 1) CCDF и PSD
    papr_stat = zeros(N_sym_stat_p2, 1);
    pxx_acc = 0;
    n_batches_stat = ceil(N_sym_stat_p2 / batch_size_p2);
    for b = 1:batch_size_p2:N_sym_stat_p2
        e = min(b + batch_size_p2 - 1, N_sym_stat_p2);
        nb = e - b + 1;

        frame_b = zeros(Nfft_os, nb);
        frame_b(idx_unsh_p2, :) = data_stat_p2(:, b:e);
        sig_b = ifft(frame_b, Nfft_os, 1) * L_os;

        if ~isinf(threshold)
            mask_clip = abs(sig_b) > threshold;
            sig_b(mask_clip) = threshold .* (sig_b(mask_clip) ./ abs(sig_b(mask_clip)));
        end

        pwr = abs(sig_b).^2;
        papr_stat(b:e) = 10 * log10(max(pwr, [], 1) ./ mean(pwr, 1));

        [pxx_b, f_freq_p2] = pwelch(sig_b(:), win_p2, Nfft_os/2, Nfft_os, L_os, 'centered');
        pxx_acc = pxx_acc + pxx_b;
    end
    results_ccdf_p2(i, :) = mean(papr_stat > x_grid_p2, 1);
    results_psd_p2{i} = [f_freq_p2, 10 * log10(pxx_acc / n_batches_stat)];

    % 2) BER
    tx_syms_ber = zeros(N_sub_p2, N_sym_ber_p2);
    p_sig_sum = 0;
    n_samp_tot = 0;
    for b = 1:batch_size_p2:N_sym_ber_p2
        e = min(b + batch_size_p2 - 1, N_sym_ber_p2);
        nb = e - b + 1;

        frame_b = zeros(Nfft_os, nb);
        frame_b(idx_unsh_p2, :) = data_ber_p2(:, b:e);
        sig_b = ifft(frame_b, Nfft_os, 1) * L_os;

        if ~isinf(threshold)
            mask_clip = abs(sig_b) > threshold;
            sig_b(mask_clip) = threshold .* (sig_b(mask_clip) ./ abs(sig_b(mask_clip)));
        end

        p_sig_sum = p_sig_sum + sum(abs(sig_b(:)).^2);
        n_samp_tot = n_samp_tot + numel(sig_b);
        rx_fft_b = fft(sig_b, Nfft_os, 1);
        tx_syms_ber(:, b:e) = rx_fft_b(idx_unsh_p2, :) / L_os;
    end
    p_sig = p_sig_sum / n_samp_tot;

    for k = 1:length(EbNo_dB_p2)
        snr_val = EbNo_dB_p2(k) + 10*log10(log2(M_qam)) + 10*log10(N_sub_p2 / Nfft_os);
        sigma_n2 = p_sig / 10^(snr_val / 10);
        noise_var_freq = Nfft_os * sigma_n2 / (L_os^2);
        rx_syms = tx_syms_ber + sqrt(noise_var_freq / 2) * (randn(size(tx_syms_ber)) + 1j * randn(size(tx_syms_ber)));
        rx_bits = qamdemod(rx_syms(:), M_qam, 'OutputType', 'bit', 'UnitAveragePower', true);
        results_ber_p2(k, i) = mean(bits_ber_p2 ~= rx_bits);
    end
end

colors_p2 = [0 0.447 0.741; 0.85 0.325 0.098; 0.929 0.694 0.125; 0.494 0.184 0.556];
markers_p2 = {'none', 'o', 's', 'd'};

figure('Color', 'w', 'Name', 'Пункт 2: Влияние жёсткого ограничения на PAPR');
hold on;
for i = 1:length(CR_dB_list_p2)
    y_data = results_ccdf_p2(i, :);
    mask = y_data > 0;
    semilogy(x_grid_p2(mask), y_data(mask), 'LineWidth', 1.8, 'Color', colors_p2(i,:), ...
        'DisplayName', get_leg_ru(CR_dB_list_p2(i)));
end
hold off;
set(gca, 'YScale', 'log', 'Color', 'w', 'FontSize', 10);
grid on; box on;
xlim([0 14]);
ylim([1/N_sym_stat_p2 1]);
xlabel('PAPR, дБ');
ylabel('CCDF = P(PAPR > PAPR_0)');
title('Влияние жёсткого ограничения на PAPR');
legend('show', 'Location', 'southwest');

figure('Color', 'w', 'Name', 'Пункт 2: Энергетический спектр при разном уровне ограничения');
hold on;
for i = 1:length(CR_dB_list_p2)
    plot(results_psd_p2{i}(:, 1), results_psd_p2{i}(:, 2), 'LineWidth', 1.6, ...
        'Color', colors_p2(i,:), 'DisplayName', get_leg_ru(CR_dB_list_p2(i)));
end
hold off;
set(gca, 'Color', 'w', 'FontSize', 10);
grid on; box on;
xlim([-0.5 0.5]);
ylim([-75 -30]);
xlabel('Нормированная частота относительно базовой частоты дискретизации');
ylabel('PSD, дБ/Гц');
title('Энергетический спектр при разном уровне ограничения');
legend('show', 'Location', 'south');

figure('Color', 'w', 'Name', 'Пункт 2: Помехоустойчивость при жёстком ограничении');
semilogy(EbNo_dB_p2, berawgn(EbNo_dB_p2, 'qam', M_qam), 'k--', 'LineWidth', 1.8, 'DisplayName', 'Теория 16-QAM');
hold on;
for i = 1:length(CR_dB_list_p2)
    semilogy(EbNo_dB_p2, results_ber_p2(:, i), 'LineWidth', 1.6, ...
        'Color', colors_p2(i,:), 'Marker', markers_p2{i}, 'MarkerSize', 6, ...
        'DisplayName', get_leg_ru(CR_dB_list_p2(i)));
end
hold off;
set(gca, 'YScale', 'log', 'Color', 'w', 'FontSize', 10);
grid on; box on;
xlim([0 18]);
ylim([1e-5 1]);
xlabel('E_b/N_0, дБ');
ylabel('BER');
title('Помехоустойчивость при жёстком ограничении');
legend('show', 'Location', 'southwest');


%% ПУНКТ 3. Итерационное ограничение и фильтрация (Clipping and Filtering - C&F)

fprintf('[Пункт 3/5] Итерационное ограничение и фильтрация (C&F, CR = 4 дБ)...\n');

N_sub_p3 = 1024;
CP_p3 = 128;
CR_dB_p3 = 4;
Scenarios_p3 = [0, 1, 3, 5];
EbNo_dB_p3 = 0:2:16;
N_sym_stat_p3 = 5000;
N_sym_ber_p3 = 3000;
x_grid_p3 = 0:0.1:14;

idx_active_p3 = Nfft_os/2 - N_sub_p3/2 + 1 : Nfft_os/2 + N_sub_p3/2;
idx_unsh_p3 = mod((idx_active_p3 - 1) - Nfft_os/2, Nfft_os) + 1;
filter_mask_unsh_p3 = false(Nfft_os, 1);
filter_mask_unsh_p3(idx_unsh_p3) = true;

bits_stat_p3 = randi([0 1], log2(M_qam)*N_sub_p3*N_sym_stat_p3, 1);
data_stat_p3 = reshape(qammod(bits_stat_p3, M_qam, 'InputType', 'bit', 'UnitAveragePower', true), N_sub_p3, N_sym_stat_p3);

bits_ber_p3 = randi([0 1], log2(M_qam)*N_sub_p3*N_sym_ber_p3, 1);
data_ber_p3 = reshape(qammod(bits_ber_p3, M_qam, 'InputType', 'bit', 'UnitAveragePower', true), N_sub_p3, N_sym_ber_p3);

frame_tmp = zeros(Nfft_os, 1000);
frame_tmp(idx_unsh_p3, :) = data_stat_p3(:, 1:1000);
sigma_p3 = std(reshape(ifft(frame_tmp, Nfft_os, 1) * L_os, [], 1));
clear frame_tmp;
threshold_p3 = 10^(CR_dB_p3/20) * sigma_p3;

results_ccdf_p3 = zeros(length(Scenarios_p3), length(x_grid_p3));
results_psd_p3 = cell(length(Scenarios_p3), 1);
results_ber_p3 = zeros(length(EbNo_dB_p3), length(Scenarios_p3));

win_p3 = hamming(Nfft_os);
batch_size_p3 = 1000;

for i = 1:length(Scenarios_p3)
    n_iter = Scenarios_p3(i);

    % 1) CCDF и PSD
    papr_stat = zeros(N_sym_stat_p3, 1);
    pxx_acc = 0;
    n_batches_stat = ceil(N_sym_stat_p3 / batch_size_p3);
    for b = 1:batch_size_p3:N_sym_stat_p3
        e = min(b + batch_size_p3 - 1, N_sym_stat_p3);
        nb = e - b + 1;

        frame_b = zeros(Nfft_os, nb);
        frame_b(idx_unsh_p3, :) = data_stat_p3(:, b:e);
        cur_sig = ifft(frame_b, Nfft_os, 1) * L_os;

        for iter = 1:n_iter
            mask_clip = abs(cur_sig) > threshold_p3;
            cur_sig(mask_clip) = threshold_p3 .* (cur_sig(mask_clip) ./ abs(cur_sig(mask_clip)));
            spec = fft(cur_sig, Nfft_os, 1);
            spec(~filter_mask_unsh_p3, :) = 0;
            cur_sig = ifft(spec, Nfft_os, 1);
        end

        pwr = abs(cur_sig).^2;
        papr_stat(b:e) = 10 * log10(max(pwr, [], 1) ./ mean(pwr, 1));

        [pxx_b, f_freq_p3] = pwelch(cur_sig(:), win_p3, Nfft_os/2, Nfft_os, L_os, 'centered');
        pxx_acc = pxx_acc + pxx_b;
    end
    results_ccdf_p3(i, :) = mean(papr_stat > x_grid_p3, 1);
    results_psd_p3{i} = [f_freq_p3, 10 * log10(pxx_acc / n_batches_stat)];

    % 2) BER
    tx_syms_ber = zeros(N_sub_p3, N_sym_ber_p3);
    p_sig_sum = 0;
    n_samp_tot = 0;
    for b = 1:batch_size_p3:N_sym_ber_p3
        e = min(b + batch_size_p3 - 1, N_sym_ber_p3);
        nb = e - b + 1;

        frame_b = zeros(Nfft_os, nb);
        frame_b(idx_unsh_p3, :) = data_ber_p3(:, b:e);
        cur_sig = ifft(frame_b, Nfft_os, 1) * L_os;

        for iter = 1:n_iter
            mask_clip = abs(cur_sig) > threshold_p3;
            cur_sig(mask_clip) = threshold_p3 .* (cur_sig(mask_clip) ./ abs(cur_sig(mask_clip)));
            spec = fft(cur_sig, Nfft_os, 1);
            spec(~filter_mask_unsh_p3, :) = 0;
            cur_sig = ifft(spec, Nfft_os, 1);
        end

        p_sig_sum = p_sig_sum + sum(abs(cur_sig(:)).^2);
        n_samp_tot = n_samp_tot + numel(cur_sig);
        rx_fft_b = fft(cur_sig, Nfft_os, 1);
        tx_syms_ber(:, b:e) = rx_fft_b(idx_unsh_p3, :) / L_os;
    end
    p_sig = p_sig_sum / n_samp_tot;

    for k = 1:length(EbNo_dB_p3)
        snr_val = EbNo_dB_p3(k) + 10*log10(log2(M_qam)) + 10*log10(N_sub_p3 / Nfft_os);
        sigma_n2 = p_sig / 10^(snr_val / 10);
        noise_var_freq = Nfft_os * sigma_n2 / (L_os^2);
        rx_syms = tx_syms_ber + sqrt(noise_var_freq / 2) * (randn(size(tx_syms_ber)) + 1j * randn(size(tx_syms_ber)));
        rx_bits = qamdemod(rx_syms(:), M_qam, 'OutputType', 'bit', 'UnitAveragePower', true);
        results_ber_p3(k, i) = mean(bits_ber_p3 ~= rx_bits);
    end
end

colors_p3 = [0 0 0; 0 0.447 0.741; 0.85 0.325 0.098; 0.466 0.674 0.188];
markers_p3 = {'none', 'o', 's', '^'};
line_styles_p3 = {'--', '-', '-', '-'};

figure('Color', 'w', 'Name', 'Пункт 3: Снижение PAPR методом C&F');
hold on;
for i = 1:length(Scenarios_p3)
    y_data = results_ccdf_p3(i, :);
    mask = y_data > 0;
    semilogy(x_grid_p3(mask), y_data(mask), 'LineWidth', 1.8, ...
        'Color', colors_p3(i,:), 'LineStyle', line_styles_p3{i}, ...
        'DisplayName', get_lbl_ru(Scenarios_p3(i)));
end
hold off;
set(gca, 'YScale', 'log', 'Color', 'w', 'FontSize', 10);
grid on; box on;
xlim([0 14]);
ylim([1/N_sym_stat_p3 1]);
xlabel('PAPR, дБ');
ylabel('CCDF = P(PAPR > PAPR_0)');
title('Снижение PAPR методом Clipping and Filtering');
legend('show', 'Location', 'southwest');

figure('Color', 'w', 'Name', 'Пункт 3: Спектр после C&F');
hold on;
for i = 1:length(Scenarios_p3)
    plot(results_psd_p3{i}(:, 1), results_psd_p3{i}(:, 2), 'LineWidth', 1.6, ...
        'Color', colors_p3(i,:), 'LineStyle', line_styles_p3{i}, ...
        'DisplayName', get_lbl_ru(Scenarios_p3(i)));
end
hold off;
set(gca, 'Color', 'w', 'FontSize', 10);
grid on; box on;
xlim([-0.5 0.5]);
ylim([-75 -30]);
xlabel('Нормированная частота относительно базовой частоты дискретизации');
ylabel('PSD, дБ/Гц');
title(['Спектр после C&F (CR = ' num2str(CR_dB_p3) ' дБ)']);
legend('show', 'Location', 'south');

figure('Color', 'w', 'Name', 'Пункт 3: Помехоустойчивость при C&F');
semilogy(EbNo_dB_p3, berawgn(EbNo_dB_p3, 'qam', M_qam), 'k:', 'LineWidth', 1.8, 'DisplayName', 'Теория 16-QAM');
hold on;
for i = 1:length(Scenarios_p3)
    semilogy(EbNo_dB_p3, results_ber_p3(:, i), 'LineWidth', 1.6, ...
        'Color', colors_p3(i,:), 'LineStyle', line_styles_p3{i}, ...
        'Marker', markers_p3{i}, 'MarkerSize', 6, ...
        'DisplayName', get_lbl_ru(Scenarios_p3(i)));
end
hold off;
set(gca, 'YScale', 'log', 'Color', 'w', 'FontSize', 10);
grid on; box on;
xlim([0 16]);
ylim([1e-5 1]);
xlabel('E_b/N_0, дБ');
ylabel('BER');
title(['Помехоустойчивость при C&F (CR = ' num2str(CR_dB_p3) ' дБ)']);
legend('show', 'Location', 'southwest');


%% ПУНКТ 4. Метод SLM (Selected Mapping) с 4-фазным алфавитом

fprintf('[Пункт 4/5] Моделирование SLM метода (4 фазы, 600 символов)...\n');

N_sub_p4 = 1024;
U_list_p4 = [1, 4, 16, 128, 516];
N_sym_p4 = 600;
x_grid_p4 = 0:0.1:14;
results_ccdf_p4 = zeros(length(U_list_p4), length(x_grid_p4));
phase_alphabet_p4 = single([1, 1j, -1, -1j]);

bits_p4 = randi([0 1], log2(M_qam)*N_sub_p4*N_sym_p4, 1);
data_p4 = single(reshape(qammod(bits_p4, M_qam, 'InputType', 'bit', 'UnitAveragePower', true), N_sub_p4, N_sym_p4));

% Точное полифазное разложение 8192-точечного IFFT для 1024 активных поднесущих (8 x 1024-точечных IFFT)
ratio_os_p4 = Nfft_os / N_sub_p4; % = 8
k_vec_p4 = [0:(N_sub_p4/2 - 1), -(N_sub_p4/2):-1].';
twiddle_p4 = single(exp(1j * 2 * pi * (k_vec_p4 * (0:ratio_os_p4 - 1)) / Nfft_os));

for k = 1:length(U_list_p4)
    U_eff = U_list_p4(k);
    winner_papr_dB = zeros(N_sym_p4, 1);

    for s = 1:N_sym_p4
        X_curr = data_p4(:, s);
        if U_eff == 1
            X_candidates = X_curr;
        else
            phase_indices = randi([1, 4], N_sub_p4, U_eff);
            P = phase_alphabet_p4(phase_indices);
            P(:, 1) = 1;
            X_candidates = X_curr .* P;
        end

        max_pwr = zeros(1, U_eff, 'single');
        sum_pwr = zeros(1, U_eff, 'single');
        for r = 1:ratio_os_p4
            xr_pwr = abs(ifft(X_candidates .* twiddle_p4(:, r), N_sub_p4, 1)).^2;
            max_pwr = max(max_pwr, max(xr_pwr, [], 1));
            sum_pwr = sum_pwr + sum(xr_pwr, 1);
        end
        papr_vals = (max_pwr * Nfft_os) ./ sum_pwr;
        winner_papr_dB(s) = 10 * log10(double(min(papr_vals)));
    end

    results_ccdf_p4(k, :) = mean(winner_papr_dB > x_grid_p4, 1);
end

figure('Color', 'w', 'Name', 'Пункт 4: Эффективность метода SLM');
colors_p4 = [0 0 0; 1 0 0; 0 0 1; 0 0.5 0; 0.5 0 0.5];
markers_p4 = {'none', 'o', 's', '^', 'd'};
hold on;
for k = 1:length(U_list_p4)
    y_data = results_ccdf_p4(k, :);
    mask = y_data > 0;
    x_plot = x_grid_p4(mask);
    y_plot = y_data(mask);
    if U_list_p4(k) == 1
        lbl = 'Без SLM (U = 1)';
        lw = 2.0;
    else
        lbl = sprintf('SLM, U = %d (4 фазы)', U_list_p4(k));
        lw = 1.6;
    end
    semilogy(x_plot, y_plot, 'LineWidth', lw, 'Color', colors_p4(k,:), ...
        'Marker', markers_p4{k}, 'MarkerSize', 6, 'MarkerIndices', 1:12:length(y_plot), ...
        'DisplayName', lbl);
end
hold off;
set(gca, 'YScale', 'log', 'Color', 'w', 'FontSize', 10);
grid on; box on;
xlim([0 14]);
ylim([1/N_sym_p4 1]);
xlabel('PAPR, дБ');
ylabel('CCDF = P(PAPR > PAPR_0)');
title('Эффективность метода SLM с 4-фазным алфавитом');
legend('show', 'Location', 'southwest');


%% ПУНКТ 5. Метод PTS (Partial Transmit Sequence)

fprintf('[Пункт 5/5] Моделирование PTS метода (2000 символов)...\n');

N_sub_p5 = 1024;
V_list_p5 = [1, 2, 4, 8];
N_sym_p5 = 2000;
x_grid_p5 = 0:0.1:14;
results_ccdf_p5 = zeros(length(V_list_p5), length(x_grid_p5));

bits_p5 = randi([0 1], log2(M_qam)*N_sub_p5*N_sym_p5, 1);
data_p5 = single(reshape(qammod(bits_p5, M_qam, 'InputType', 'bit', 'UnitAveragePower', true), N_sub_p5, N_sym_p5));

idx_active_p5 = Nfft_os/2 - N_sub_p5/2 + 1 : Nfft_os/2 + N_sub_p5/2;
idx_unsh_p5 = mod((idx_active_p5 - 1) - Nfft_os/2, Nfft_os) + 1;

for k = 1:length(V_list_p5)
    V = V_list_p5(k);
    if V > 1
        phase_combs = single([ones(2^(V-1), 1), 1 - 2 * ff2n(V-1)].'); % V x 2^(V-1)
    else
        phase_combs = single(1);
    end

    winner_papr_dB = zeros(N_sym_p5, 1);
    block_size = floor(N_sub_p5 / V);
    frame_temp = zeros(Nfft_os, V, 'single');

    for s = 1:N_sym_p5
        X_curr = data_p5(:, s);
        frame_temp(:) = 0;
        for v = 1:V
            if v < V
                sub_idx = (v-1)*block_size + 1 : v*block_size;
            else
                sub_idx = (v-1)*block_size + 1 : N_sub_p5;
            end
            frame_temp(idx_unsh_p5(sub_idx), v) = X_curr(sub_idx);
        end

        partial_time = ifft(frame_temp, Nfft_os, 1);
        cand_sigs = partial_time * phase_combs;
        pwr = abs(cand_sigs).^2;
        papr_vals = max(pwr, [], 1) ./ mean(pwr, 1);
        winner_papr_dB(s) = 10 * log10(double(min(papr_vals)));
    end

    results_ccdf_p5(k, :) = mean(winner_papr_dB > x_grid_p5, 1);
end

figure('Color', 'w', 'Name', 'Пункт 5: Эффективность метода PTS');
colors_p5 = [0 0 0; 1 0 0; 0 0 1; 0 0.5 0];
markers_p5 = {'none', 'o', 's', '^'};
hold on;
for k = 1:length(V_list_p5)
    y_data = results_ccdf_p5(k, :);
    mask = y_data > 0;
    x_plot = x_grid_p5(mask);
    y_plot = y_data(mask);
    if V_list_p5(k) == 1
        lbl = 'Исходный сигнал (V = 1)';
        lw = 2.0;
    else
        lbl = sprintf('PTS, V = %d', V_list_p5(k));
        lw = 1.6;
    end
    semilogy(x_plot, y_plot, 'LineWidth', lw, 'Color', colors_p5(k,:), ...
        'Marker', markers_p5{k}, 'MarkerSize', 6, 'MarkerIndices', 1:12:length(y_plot), ...
        'DisplayName', lbl);
end
hold off;
set(gca, 'YScale', 'log', 'Color', 'w', 'FontSize', 10);
grid on; box on;
xlim([0 14]);
ylim([1/N_sym_p5 1]);
xlabel('PAPR, дБ');
ylabel('CCDF = P(PAPR > PAPR_0)');
title('Эффективность метода PTS при разном числе блоков');
legend('show', 'Location', 'southwest');

fprintf('\nВСЕ РАСЧЕТЫ И ГРАФИКИ УСПЕШНО ВЫПОЛНЕНЫ!\n');


%% ВСПОМОГАТЕЛЬНЫЕ ФУНКЦИИ

function s = get_leg_ru(val)
    if isinf(val)
        s = 'Без ограничения';
    else
        s = sprintf('CR = %d дБ', val);
    end
end

function s = get_lbl_ru(n)
    if n == 0
        s = 'Без ограничения';
    elseif n == 1
        s = '1 итерация';
    elseif any(mod(n, 10) == [2, 3, 4]) && ~any(mod(n, 100) == [12, 13, 14])
        s = sprintf('%d итерации', n);
    else
        s = sprintf('%d итераций', n);
    end
end
