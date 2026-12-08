clc; clear; close all;
rng(42);
fprintf('ЛАБОРАТОРНАЯ РАБОТА: Исследование PAPR и методов его снижения\n\n');

Nfft = 2048;               % Размер преобразования Фурье
M_qam = 16;                % Модуляция 16-QAM

%% ПУНКТ 1. Исследование зависимости CCDF пик-фактора от кол-ва поднесущих

fprintf('[Пункт 1/5] Исследование зависимости CCDF от числа активных поднесущих...\n');

N_sub_list_p1 = [64, 128, 256, 512, 1024];
N_avg_p1 = 100;            % Количество реализаций для усреднения
N_sym_p1 = 50;             % Символов в одной реализации
x_grid_p1 = 0:0.2:12;
f_ccdf_p1 = zeros(length(N_sub_list_p1), length(x_grid_p1));

for m = 1:length(N_sub_list_p1)
    curr_N_sub = N_sub_list_p1(m);
    start_idx = Nfft/2 - curr_N_sub/2 + 1;
    idx_range = start_idx : (start_idx + curr_N_sub - 1);

    ccdf_acc = zeros(1, length(x_grid_p1));
    for avg = 1:N_avg_p1
        data_idx = randi([0 M_qam-1], curr_N_sub, N_sym_p1);
        mod_data = qammod(data_idx, M_qam, 'UnitAveragePower', true);

        frame_f = zeros(Nfft, N_sym_p1);
        frame_f(idx_range, :) = mod_data;
        tx_signal = ifft(ifftshift(frame_f, 1), Nfft, 1);

        % PAPR считается отдельно для каждого OFDM-символа
        pwr = abs(tx_signal).^2;
        papr_sym_dB = 10 * log10(max(pwr, [], 1) ./ mean(pwr, 1));
        ccdf_acc = ccdf_acc + mean(papr_sym_dB(:) > x_grid_p1, 1);
    end

    f_ccdf_p1(m, :) = ccdf_acc / N_avg_p1;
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
xlim([0 12]);
xticks(0:1:12);
ylim([1/(N_avg_p1 * N_sym_p1) 1]);
xlabel('PAPR, дБ');
ylabel('CCDF = P(PAPR > PAPR_0)');
title('Зависимость CCDF пик-фактора от числа активных поднесущих');
legend('show', 'Location', 'southwest');


%% ПУНКТ 2. Исследование влияния жёсткого ограничения (Clipping) на CCDF, PSD и BER

fprintf('[Пункт 2/5] Исследование влияния Clipping (Без ограничения, 8, 6, 4 дБ)...\n');

N_sub_p2 = 1024;
CP_p2 = 128;
% CR задаёт порог ограничения амплитуды A = 10^(CR/20) * sigma,
% где sigma = sqrt(N_sub_p2) / Nfft - СКО амплитуды неискажённого OFDM-сигнала
CR_dB_list_p2 = [Inf, 8, 6, 4];
sigma_p2 = sqrt(N_sub_p2) / Nfft;
EbNo_dB_p2 = 0:2:18;
N_avg_stat_p2 = 100;
N_sym_stat_p2 = 50;
N_avg_ber_p2 = 40;
N_sym_ber_p2 = 50;
x_grid_p2 = 0:0.2:12;

idx_active_p2 = Nfft/2 - N_sub_p2/2 + 1 : Nfft/2 + N_sub_p2/2;

results_ccdf_p2 = zeros(length(CR_dB_list_p2), length(x_grid_p2));
results_psd_p2 = cell(length(CR_dB_list_p2), 1);
results_ber_p2 = zeros(length(EbNo_dB_p2), length(CR_dB_list_p2));


win_p2 = hamming(Nfft);
peak_acc_p2 = 0;

for i = 1:length(CR_dB_list_p2)
    cr_val = CR_dB_list_p2(i);
    if isinf(cr_val)
        threshold = Inf;
    else
        threshold = 10^(cr_val/20) * sigma_p2;
    end

    % CCDF и PSD 
    ccdf_acc = zeros(1, length(x_grid_p2));
    pxx_acc = 0;
    for avg = 1:N_avg_stat_p2
        bits_stat = randi([0 1], log2(M_qam)*N_sub_p2*N_sym_stat_p2, 1);
        data_stat = reshape(qammod(bits_stat, M_qam, 'InputType', 'bit', 'UnitAveragePower', true), N_sub_p2, N_sym_stat_p2);

        frame_b = zeros(Nfft, N_sym_stat_p2);
        frame_b(idx_active_p2, :) = data_stat;
        sig_b = ifft(ifftshift(frame_b, 1), Nfft, 1);

        if isinf(threshold)
            peak_acc_p2 = peak_acc_p2 + max(abs(sig_b(:)));
        else
            mask_clip = abs(sig_b) > threshold;
            sig_b(mask_clip) = threshold .* (sig_b(mask_clip) ./ abs(sig_b(mask_clip)));
        end

        pwr = abs(sig_b).^2;
        papr_stat = 10 * log10(max(pwr, [], 1) ./ mean(pwr, 1));
        ccdf_acc = ccdf_acc + mean(papr_stat(:) > x_grid_p2, 1);

        [pxx_b, f_freq_p2] = pwelch(sig_b(:), win_p2, Nfft/2, Nfft, 1, 'centered');
        pxx_acc = pxx_acc + pxx_b;
    end
    results_ccdf_p2(i, :) = ccdf_acc / N_avg_stat_p2;
    results_psd_p2{i} = [f_freq_p2, 10 * log10(pxx_acc / N_avg_stat_p2)];

    % BER
    for k = 1:length(EbNo_dB_p2)
        ber_acc = 0;
        for avg = 1:N_avg_ber_p2
            % Передатчик
            bits_ber = randi([0 1], log2(M_qam)*N_sub_p2*N_sym_ber_p2, 1);
            data_ber = reshape(qammod(bits_ber, M_qam, 'InputType', 'bit', 'UnitAveragePower', true), N_sub_p2, N_sym_ber_p2);
            frame_b = zeros(Nfft, N_sym_ber_p2);
            frame_b(idx_active_p2, :) = data_ber;
            sig_b = ifft(ifftshift(frame_b, 1), Nfft, 1);

            if ~isinf(threshold)
                mask_clip = abs(sig_b) > threshold;
                sig_b(mask_clip) = threshold .* (sig_b(mask_clip) ./ abs(sig_b(mask_clip)));
            end

            % Циклический префикс -> АБГШ -> Удаление ЦП
            tx_cp = [sig_b(end - CP_p2 + 1:end, :); sig_b];
            Eb = mean(abs(qammod(0:M_qam-1, M_qam, 'UnitAveragePower', true)).^2) / log2(M_qam) / Nfft;
            N0 = Eb / 10^(EbNo_dB_p2(k) / 10);
            rx_cp = tx_cp + sqrt(N0 / 2) * (randn(size(tx_cp)) + 1j * randn(size(tx_cp)));
            rx_sig = rx_cp(CP_p2 + 1:end, :);

            % Приёмник
            rx_fft_b = fftshift(fft(rx_sig, Nfft, 1), 1);
            rx_syms = rx_fft_b(idx_active_p2, :);
            rx_bits = qamdemod(rx_syms(:), M_qam, 'OutputType', 'bit', 'UnitAveragePower', true);
            ber_acc = ber_acc + mean(bits_ber ~= rx_bits);
        end
        results_ber_p2(k, i) = ber_acc / N_avg_ber_p2;
    end
end

peak_ref_p2 = peak_acc_p2 / N_avg_stat_p2;
colors_p2 = [0 0.447 0.741; 0.85 0.325 0.098; 0.929 0.694 0.125; 0.494 0.184 0.556];
markers_p2 = {'none', 'o', 's', 'd'};

figure('Color', 'w', 'Name', 'Пункт 2: Влияние жёсткого ограничения на PAPR');
hold on;
for i = 1:length(CR_dB_list_p2)
    y_data = results_ccdf_p2(i, :);
    mask = y_data > 0;
    semilogy(x_grid_p2(mask), y_data(mask), 'LineWidth', 1.8, 'Color', colors_p2(i,:), ...
        'DisplayName', get_leg_ru(CR_dB_list_p2(i), sigma_p2, peak_ref_p2));
end
hold off;
set(gca, 'YScale', 'log', 'Color', 'w', 'FontSize', 10);
grid on; box on;
xlim([0 12]);
xticks(0:1:12);
ylim([1/(N_avg_stat_p2 * N_sym_stat_p2) 1]);
xlabel('PAPR, дБ');
ylabel('CCDF = P(PAPR > PAPR_0)');
title('Влияние жёсткого ограничения на PAPR');
legend('show', 'Location', 'southwest');

figure('Color', 'w', 'Name', 'Пункт 2: Энергетический спектр при разном уровне ограничения');
hold on;
for i = 1:length(CR_dB_list_p2)
    plot(results_psd_p2{i}(:, 1), results_psd_p2{i}(:, 2), 'LineWidth', 1.6, ...
        'Color', colors_p2(i,:), 'DisplayName', get_leg_ru(CR_dB_list_p2(i), sigma_p2, peak_ref_p2));
end
hold off;
set(gca, 'Color', 'w', 'FontSize', 10);
grid on; box on;
xlim([-0.5 0.5]);
ylim([-75 -30]);
xlabel('Нормированная частота f / F_s');
ylabel('PSD, дБ/Гц');
title('Энергетический спектр при разном уровне ограничения');
legend('show', 'Location', 'south');

figure('Color', 'w', 'Name', 'Пункт 2: Помехоустойчивость при жёстком ограничении');
semilogy(EbNo_dB_p2, berawgn(EbNo_dB_p2, 'qam', M_qam), 'k--', 'LineWidth', 1.8, 'DisplayName', 'Теория 16-QAM');
hold on;
for i = 1:length(CR_dB_list_p2)
    semilogy(EbNo_dB_p2, results_ber_p2(:, i), 'LineWidth', 1.6, ...
        'Color', colors_p2(i,:), 'Marker', markers_p2{i}, 'MarkerSize', 6, ...
        'DisplayName', get_leg_ru(CR_dB_list_p2(i), sigma_p2, peak_ref_p2));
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


%% ПУНКТ 3. Итерационное ограничение и фильтрация (Clipping and Filtering)

fprintf('[Пункт 3/5] Итерационное ограничение и фильтрация (C&F, CR = 4 дБ)...\n');

N_sub_p3 = 1024;
CP_p3 = 128;
CR_dB_p3 = 4;
Scenarios_p3 = [0, 1, 3, 5];
EbNo_dB_p3 = 0:2:16;
N_avg_stat_p3 = 100;
N_sym_stat_p3 = 50;
N_avg_ber_p3 = 40;
N_sym_ber_p3 = 50;
x_grid_p3 = 0:0.2:12;

idx_active_p3 = Nfft/2 - N_sub_p3/2 + 1 : Nfft/2 + N_sub_p3/2;
filter_mask_p3 = false(Nfft, 1);
filter_mask_p3(idx_active_p3) = true;

sigma_p3 = sqrt(N_sub_p3) / Nfft;
threshold_p3 = 10^(CR_dB_p3/20) * sigma_p3;

results_ccdf_p3 = zeros(length(Scenarios_p3), length(x_grid_p3));
results_psd_p3 = cell(length(Scenarios_p3), 1);
results_ber_p3 = zeros(length(EbNo_dB_p3), length(Scenarios_p3));

win_p3 = hamming(Nfft);
pxx_clip_only_acc = 0;
peak_acc_p3 = 0;

for i = 1:length(Scenarios_p3)
    n_iter = Scenarios_p3(i);

    % CCDF и PSD 
    ccdf_acc = zeros(1, length(x_grid_p3));
    pxx_acc = 0;
    for avg = 1:N_avg_stat_p3
        bits_stat = randi([0 1], log2(M_qam)*N_sub_p3*N_sym_stat_p3, 1);
        data_stat = reshape(qammod(bits_stat, M_qam, 'InputType', 'bit', 'UnitAveragePower', true), N_sub_p3, N_sym_stat_p3);

        frame_b = zeros(Nfft, N_sym_stat_p3);
        frame_b(idx_active_p3, :) = data_stat;
        cur_sig = ifft(ifftshift(frame_b, 1), Nfft, 1);

        if n_iter == 0
            peak_acc_p3 = peak_acc_p3 + max(abs(cur_sig(:)));
            sig_clip_only = cur_sig;
            mask_co = abs(sig_clip_only) > threshold_p3;
            sig_clip_only(mask_co) = threshold_p3 .* (sig_clip_only(mask_co) ./ abs(sig_clip_only(mask_co)));
            [pxx_co, f_freq_p3] = pwelch(sig_clip_only(:), win_p3, Nfft/2, Nfft, 1, 'centered');
            pxx_clip_only_acc = pxx_clip_only_acc + pxx_co;
        end

        for iter = 1:n_iter
            mask_clip = abs(cur_sig) > threshold_p3;
            cur_sig(mask_clip) = threshold_p3 .* (cur_sig(mask_clip) ./ abs(cur_sig(mask_clip)));
            spec = fftshift(fft(cur_sig, Nfft, 1), 1);
            spec(~filter_mask_p3, :) = 0;
            cur_sig = ifft(ifftshift(spec, 1), Nfft, 1);
        end

        pwr = abs(cur_sig).^2;
        papr_stat = 10 * log10(max(pwr, [], 1) ./ mean(pwr, 1));
        ccdf_acc = ccdf_acc + mean(papr_stat(:) > x_grid_p3, 1);

        [pxx_b, f_freq_p3] = pwelch(cur_sig(:), win_p3, Nfft/2, Nfft, 1, 'centered');
        pxx_acc = pxx_acc + pxx_b;
    end
    results_ccdf_p3(i, :) = ccdf_acc / N_avg_stat_p3;
    results_psd_p3{i} = [f_freq_p3, 10 * log10(pxx_acc / N_avg_stat_p3)];

    % BER
    for k = 1:length(EbNo_dB_p3)
        ber_acc = 0;
        for avg = 1:N_avg_ber_p3
            % Передатчик
            bits_ber = randi([0 1], log2(M_qam)*N_sub_p3*N_sym_ber_p3, 1);
            data_ber = reshape(qammod(bits_ber, M_qam, 'InputType', 'bit', 'UnitAveragePower', true), N_sub_p3, N_sym_ber_p3);
            frame_b = zeros(Nfft, N_sym_ber_p3);
            frame_b(idx_active_p3, :) = data_ber;
            cur_sig = ifft(ifftshift(frame_b, 1), Nfft, 1);

            for iter = 1:n_iter
                mask_clip = abs(cur_sig) > threshold_p3;
                cur_sig(mask_clip) = threshold_p3 .* (cur_sig(mask_clip) ./ abs(cur_sig(mask_clip)));
                spec = fftshift(fft(cur_sig, Nfft, 1), 1);
                spec(~filter_mask_p3, :) = 0;
                cur_sig = ifft(ifftshift(spec, 1), Nfft, 1);
            end

            % Циклический префикс -> АБГШ -> Удаление ЦП
            tx_cp = [cur_sig(end - CP_p3 + 1:end, :); cur_sig];
            Eb = mean(abs(qammod(0:M_qam-1, M_qam, 'UnitAveragePower', true)).^2) / log2(M_qam) / Nfft;
            N0 = Eb / 10^(EbNo_dB_p3(k) / 10);
            rx_cp = tx_cp + sqrt(N0 / 2) * (randn(size(tx_cp)) + 1j * randn(size(tx_cp)));
            rx_sig = rx_cp(CP_p3 + 1:end, :);

            % Приёмник
            rx_fft_b = fftshift(fft(rx_sig, Nfft, 1), 1);
            rx_syms = rx_fft_b(idx_active_p3, :);
            rx_bits = qamdemod(rx_syms(:), M_qam, 'OutputType', 'bit', 'UnitAveragePower', true);
            ber_acc = ber_acc + mean(bits_ber ~= rx_bits);
        end
        results_ber_p3(k, i) = ber_acc / N_avg_ber_p3;
    end
end
psd_clip_only_p3 = [f_freq_p3, 10 * log10(pxx_clip_only_acc / N_avg_stat_p3)];
peak_ref_p3 = peak_acc_p3 / N_avg_stat_p3;

colors_p3 = [0 0 0; 0 0.447 0.741; 0.85 0.325 0.098; 0.466 0.674 0.188];
markers_p3 = {'none', 'o', 's', '^'};
line_styles_p3 = {'--', '-', '-', '-'};
cr_subtitle_p3 = sprintf('CR = %d дБ, %.0f%% от max(|x|)', CR_dB_p3, 100 * threshold_p3 / peak_ref_p3);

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
xlim([0 12]);
xticks(0:1:12);
ylim([1/(N_avg_stat_p3 * N_sym_stat_p3) 1]);
xlabel('PAPR, дБ');
ylabel('CCDF = P(PAPR > PAPR_0)');
title(['Снижение PAPR методом Clipping and Filtering (' cr_subtitle_p3 ')']);
legend('show', 'Location', 'southwest');

fig_psd_p3 = figure('Color', 'w', 'Name', 'Пункт 3: Спектр после C&F');
ax_main = axes('Parent', fig_psd_p3);
hold(ax_main, 'on');
plot(ax_main, psd_clip_only_p3(:, 1), psd_clip_only_p3(:, 2), 'LineWidth', 1.6, ...
    'Color', [0.929 0.694 0.125], 'LineStyle', '-.', ...
    'DisplayName', 'Только клиппирование');
for i = 1:length(Scenarios_p3)
    plot(ax_main, results_psd_p3{i}(:, 1), results_psd_p3{i}(:, 2), 'LineWidth', 1.6, ...
        'Color', colors_p3(i,:), 'LineStyle', line_styles_p3{i}, ...
        'DisplayName', get_lbl_ru(Scenarios_p3(i)));
end
hold(ax_main, 'off');
set(ax_main, 'Color', 'w', 'FontSize', 10);
grid(ax_main, 'on'); box(ax_main, 'on');
xlim(ax_main, [-0.5 0.5]);
ylim(ax_main, [-75 -30]);
xlabel(ax_main, 'Нормированная частота f / F_s');
ylabel(ax_main, 'PSD, дБ/Гц');
title(ax_main, ['Спектр после C&F (' cr_subtitle_p3 ')']);
legend(ax_main, 'show', 'Location', 'south');

ax_inset = axes('Parent', fig_psd_p3, 'Position', [0.35 0.46 0.34 0.29]);
hold(ax_inset, 'on');
plot(ax_inset, psd_clip_only_p3(:, 1), psd_clip_only_p3(:, 2), 'LineWidth', 1.6, ...
    'Color', [0.929 0.694 0.125], 'LineStyle', '-.');
for i = 1:length(Scenarios_p3)
    plot(ax_inset, results_psd_p3{i}(:, 1), results_psd_p3{i}(:, 2), 'LineWidth', 1.6, ...
        'Color', colors_p3(i,:), 'LineStyle', line_styles_p3{i});
end
hold(ax_inset, 'off');
set(ax_inset, 'Color', 'w', 'FontSize', 8);
grid(ax_inset, 'on'); box(ax_inset, 'on');
xlim(ax_inset, [-0.22 0.22]);
ylim(ax_inset, [-34.0 -32.9]);
title(ax_inset, 'Полоса пропускания (крупно)');
xlabel(ax_inset, 'f / F_s', 'FontSize', 8);
ylabel(ax_inset, 'дБ/Гц', 'FontSize', 8);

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
title(['Помехоустойчивость при C&F (' cr_subtitle_p3 ')']);
legend('show', 'Location', 'southwest');


%% ПУНКТ 4. Метод SLM (Selected Mapping) с 2-фазным алфавитом {0, pi}

fprintf('[Пункт 4/5] Моделирование SLM метода (2 фазы {0, pi})...\n');

N_sub_p4 = 1024;
U_list_p4 = [1, 4, 16, 64, 128];
N_avg_p4 = 100;
N_sym_p4 = 10;
x_grid_p4 = 0:0.2:12;
results_ccdf_p4 = zeros(length(U_list_p4), length(x_grid_p4));
phase_alphabet_p4 = [-1; 1]; % Перебор двух фаз {0, pi}

idx_active_p4 = Nfft/2 - N_sub_p4/2 + 1 : Nfft/2 + N_sub_p4/2;

for k = 1:length(U_list_p4)
    U_eff = U_list_p4(k);
    ccdf_acc = zeros(1, length(x_grid_p4));

    for avg = 1:N_avg_p4
        bits_p4 = randi([0 1], log2(M_qam)*N_sub_p4*N_sym_p4, 1);
        data_p4 = reshape(qammod(bits_p4, M_qam, 'InputType', 'bit', 'UnitAveragePower', true), N_sub_p4, N_sym_p4);

        min_papr_dB = zeros(N_sym_p4, 1);
        for s = 1:N_sym_p4
            X_curr = data_p4(:, s);
            if U_eff == 1
                X_candidates = X_curr;
            else
                phase_indices = randi([1, 2], N_sub_p4, U_eff);
                P = reshape(phase_alphabet_p4(phase_indices), N_sub_p4, U_eff);
                P(:, 1) = 1;
                X_candidates = X_curr .* P;
            end

            frame_cand = zeros(Nfft, U_eff);
            frame_cand(idx_active_p4, :) = X_candidates;
            tx_cand = ifft(ifftshift(frame_cand, 1), Nfft, 1);
            pwr = abs(tx_cand).^2;
            papr_vals = max(pwr, [], 1) ./ mean(pwr, 1);
            min_papr_dB(s) = 10 * log10(min(papr_vals));
        end

        ccdf_acc = ccdf_acc + mean(min_papr_dB > x_grid_p4, 1);
    end

    results_ccdf_p4(k, :) = ccdf_acc / N_avg_p4;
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
        lbl = sprintf('SLM, U = %d (фазы {0, \\pi})', U_list_p4(k));
        lw = 1.6;
    end
    semilogy(x_plot, y_plot, 'LineWidth', lw, 'Color', colors_p4(k,:), ...
        'Marker', markers_p4{k}, 'MarkerSize', 6, 'MarkerIndices', 1:5:length(y_plot), ...
        'DisplayName', lbl);
end
hold off;
set(gca, 'YScale', 'log', 'Color', 'w', 'FontSize', 10);
grid on; box on;
xlim([0 12]);
xticks(0:1:12);
ylim([1/(N_avg_p4 * N_sym_p4) 1]);
xlabel('PAPR, дБ');
ylabel('CCDF = P(PAPR > PAPR_0)');
title('Эффективность метода SLM с 2-фазным алфавитом {0, \pi}');
legend('show', 'Location', 'southwest');


%% ПУНКТ 5. Метод PTS (Partial Transmit Sequence) с 2-фазным алфавитом {0, pi}

fprintf('[Пункт 5/5] Моделирование PTS метода (2 фазы {0, pi})...\n');

N_sub_p5 = 1024;
V_list_p5 = [1, 2, 4, 8];
N_avg_p5 = 100;
N_sym_p5 = 20;
x_grid_p5 = 0:0.2:12;
results_ccdf_p5 = zeros(length(V_list_p5), length(x_grid_p5));

idx_active_p5 = Nfft/2 - N_sub_p5/2 + 1 : Nfft/2 + N_sub_p5/2;

for k = 1:length(V_list_p5)
    V = V_list_p5(k);
    % Перебор двух фаз {0, pi} (множители {+1, -1}), 1-й блок фиксирован на +1
    if V > 1
        phase_combs = [ones(2^(V-1), 1), 1 - 2 * ff2n(V-1)].'; % V x 2^(V-1)
    else
        phase_combs = 1;
    end

    block_size = floor(N_sub_p5 / V);
    ccdf_acc = zeros(1, length(x_grid_p5));

    for avg = 1:N_avg_p5
        bits_p5 = randi([0 1], log2(M_qam)*N_sub_p5*N_sym_p5, 1);
        data_p5 = reshape(qammod(bits_p5, M_qam, 'InputType', 'bit', 'UnitAveragePower', true), N_sub_p5, N_sym_p5);

        min_papr_dB = zeros(N_sym_p5, 1);
        frame_temp = zeros(Nfft, V);

        for s = 1:N_sym_p5
            X_curr = data_p5(:, s);
            frame_temp(:) = 0;
            for v = 1:V
                if v < V
                    sub_idx = (v-1)*block_size + 1 : v*block_size;
                else
                    sub_idx = (v-1)*block_size + 1 : N_sub_p5;
                end
                frame_temp(idx_active_p5(sub_idx), v) = X_curr(sub_idx);
            end

            partial_time = ifft(ifftshift(frame_temp, 1), Nfft, 1);
            cand_sigs = partial_time * phase_combs;
            pwr = abs(cand_sigs).^2;
            papr_vals = max(pwr, [], 1) ./ mean(pwr, 1);
            min_papr_dB(s) = 10 * log10(min(papr_vals));
        end

        ccdf_acc = ccdf_acc + mean(min_papr_dB > x_grid_p5, 1);
    end

    results_ccdf_p5(k, :) = ccdf_acc / N_avg_p5;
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
        lbl = sprintf('PTS, V = %d (фазы {0, \\pi})', V_list_p5(k));
        lw = 1.6;
    end
    semilogy(x_plot, y_plot, 'LineWidth', lw, 'Color', colors_p5(k,:), ...
        'Marker', markers_p5{k}, 'MarkerSize', 6, 'MarkerIndices', 1:5:length(y_plot), ...
        'DisplayName', lbl);
end
hold off;
set(gca, 'YScale', 'log', 'Color', 'w', 'FontSize', 10);
grid on; box on;
xlim([0 12]);
xticks(0:1:12);
ylim([1/(N_avg_p5 * N_sym_p5) 1]);
xlabel('PAPR, дБ');
ylabel('CCDF = P(PAPR > PAPR_0)');
title('Эффективность метода PTS при разном числе блоков (фазы {0, \pi})');
legend('show', 'Location', 'southwest');

fprintf('\nВСЕ РАСЧЕТЫ И ГРАФИКИ УСПЕШНО ВЫПОЛНЕНЫ!\n');


%% ВСПОМОГАТЕЛЬНЫЕ ФУНКЦИИ

function s = get_leg_ru(val, sigma, peak_ref)
    if isinf(val)
        s = 'Без ограничения';
    else
        pct = 100 * (10^(val/20) * sigma) / peak_ref;
        s = sprintf('CR = %d дБ (%.0f%%)', val, pct);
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
