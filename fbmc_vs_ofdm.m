clc; clear; close all;
rng(42);
fprintf('ДОПОЛНИТЕЛЬНОЕ ИССЛЕДОВАНИЕ: Сравнение OFDM и FBMC-OQAM (K = 4)\n\n');

%% Общие параметры
Nfft = 2048;               % Размер ОБПФ
N_sub = 1024;              % Число активных поднесущих
M_qam = 16;                % Модуляция 16-QAM
K = 4;                     % Коэффициент перекрытия фильтра PHYDYAS

N_avg = 100;               % Число независимых реализаций для усреднения
N_sym = 50;                % Число символов в установившемся режиме на реализацию
N_sym_gen = N_sym + 2 * K; % Запас символов для исключения краевых эффектов фильтра
x_grid = 0:0.2:12;

idx_active = Nfft/2 - N_sub/2 + 1 : Nfft/2 + N_sub/2;
k_sub = (0 : N_sub - 1).';

%% Импульсная характеристика прототип-фильтра PHYDYAS (K = 4, длина K*Nfft)
H_phydyas = [1, 0.97195983, sqrt(2)/2, 0.23514695];
n_idx = (0 : K * Nfft - 1).';
p = ones(K * Nfft, 1);
for k_h = 1:(K - 1)
    p = p + 2 * (-1)^k_h * H_phydyas(k_h + 1) * cos(2 * pi * k_h * n_idx / (K * Nfft));
end
p = p / norm(p);

%% Моделирование и расчёт CCDF пик-фактора
ccdf_ofdm_acc = zeros(1, length(x_grid));
ccdf_fbmc_acc = zeros(1, length(x_grid));

M_half = 2 * N_sym_gen;
fbmc_len = (M_half - 1) * (Nfft / 2) + K * Nfft;

for avg = 1:N_avg
    % 1) OFDM
    bits_ofdm = randi([0 1], log2(M_qam) * N_sub * N_sym, 1);
    data_ofdm = reshape(qammod(bits_ofdm, M_qam, 'InputType', 'bit', 'UnitAveragePower', true), N_sub, N_sym);

    frame_ofdm = zeros(Nfft, N_sym);
    frame_ofdm(idx_active, :) = data_ofdm;
    tx_ofdm = ifft(ifftshift(frame_ofdm, 1), Nfft, 1);

    pwr_ofdm = abs(tx_ofdm).^2;
    papr_ofdm = 10 * log10(max(pwr_ofdm, [], 1) ./ mean(pwr_ofdm, 1));
    ccdf_ofdm_acc = ccdf_ofdm_acc + mean(papr_ofdm(:) > x_grid, 1);

    % 2) FBMC-OQAM (полифазная реализация PPN-FBMC)
    bits_fbmc = randi([0 1], log2(M_qam) * N_sub * N_sym_gen, 1);
    data_fbmc = reshape(qammod(bits_fbmc, M_qam, 'InputType', 'bit', 'UnitAveragePower', true), N_sub, N_sym_gen);

    frame_half = zeros(Nfft, M_half);
    for s = 1:N_sym_gen
        m_even = 2 * (s - 1);
        m_odd = m_even + 1;
        frame_half(idx_active, m_even + 1) = real(data_fbmc(:, s)) .* (1j .^ (m_even + k_sub));
        frame_half(idx_active, m_odd + 1)  = imag(data_fbmc(:, s)) .* (1j .^ (m_odd + k_sub));
    end

    x_half = ifft(ifftshift(frame_half, 1), Nfft, 1);

    tx_fbmc = zeros(fbmc_len, 1);
    for m = 0:(M_half - 1)
        idx_start = m * (Nfft / 2) + 1;
        sig_filt = repmat(x_half(:, m + 1), K, 1) .* p;
        tx_fbmc(idx_start : idx_start + K * Nfft - 1) = ...
            tx_fbmc(idx_start : idx_start + K * Nfft - 1) + sig_filt;
    end

    % Выделяем установившийся участок (отбрасываем переходные края фильтра)
    tx_fbmc_steady = reshape(tx_fbmc(K * Nfft + 1 : (K + N_sym) * Nfft), Nfft, N_sym);
    pwr_fbmc = abs(tx_fbmc_steady).^2;
    papr_fbmc = 10 * log10(max(pwr_fbmc, [], 1) ./ mean(pwr_fbmc, 1));
    ccdf_fbmc_acc = ccdf_fbmc_acc + mean(papr_fbmc(:) > x_grid, 1);
end

ccdf_ofdm = ccdf_ofdm_acc / N_avg;
ccdf_fbmc = ccdf_fbmc_acc / N_avg;

%% Построение графика CCDF
figure('Color', 'w', 'Name', 'Сравнение CCDF пик-фактора OFDM и FBMC-OQAM');
hold on;
mask_o = ccdf_ofdm > 0;
mask_f = ccdf_fbmc > 0;
semilogy(x_grid(mask_o), ccdf_ofdm(mask_o), 'LineWidth', 1.8, 'Color', [0 0.447 0.741], ...
    'DisplayName', sprintf('OFDM (N_{data} = %d)', N_sub));
semilogy(x_grid(mask_f), ccdf_fbmc(mask_f), 'LineWidth', 1.8, 'Color', [0.85 0.325 0.098], ...
    'LineStyle', '--', 'Marker', 'o', 'MarkerSize', 5, 'MarkerIndices', 1:4:sum(mask_f), ...
    'DisplayName', sprintf('FBMC-OQAM (N_{data} = %d, K = %d)', N_sub, K));
hold off;
set(gca, 'YScale', 'log', 'Color', 'w', 'FontSize', 10);
grid on; box on;
xlim([0 12]);
xticks(0:1:12);
ylim([1/(N_avg * N_sym) 1]);
xlabel('PAPR, дБ');
ylabel('CCDF = P(PAPR > PAPR_0)');
title(sprintf('Сравнение CCDF пик-фактора OFDM и FBMC-OQAM (K = %d)', K));
legend('show', 'Location', 'southwest');

%% Теоретическая оценка вычислительной сложности (на 1 период символа Nfft)
M_ofdm     = 2 * Nfft * log2(Nfft);
M_fbmc_ppn = 4 * Nfft * (log2(Nfft) + K);
M_fbmc_fs  = 4 * K * Nfft * log2(K * Nfft) + 2 * (2 * K - 1) * N_sub;

fprintf('Вычислительная сложность (вещественных умножений на период N = %d, K = %d):\n', Nfft, K);
fprintf('  OFDM (1 ОБПФ):                %d (1.00x) -> O(N log2 N)\n', M_ofdm);
fprintf('  FBMC-OQAM (PPN-FBMC):         %d (%.2fx) -> O(N (log2 N + K))\n', M_fbmc_ppn, M_fbmc_ppn / M_ofdm);
fprintf('  FBMC-OQAM (FS-FBMC):          %d (%.2fx) -> O(K N log2(KN))\n', M_fbmc_fs, M_fbmc_fs / M_ofdm);

%% Гистограмма вычислительной сложности
figure('Color', 'w', 'Name', 'Сравнение вычислительной сложности OFDM и FBMC-OQAM');
comp_vals = [M_ofdm, M_fbmc_ppn, M_fbmc_fs];
comp_labels = {'OFDM', 'FBMC-OQAM (PPN)', 'FBMC-OQAM (FS)'};
b = bar(comp_vals, 0.55);
b.FaceColor = 'flat';
b.CData = [0 0.447 0.741; 0.85 0.325 0.098; 0.929 0.694 0.125];
ax_comp = gca;
ax_comp.YAxis.Exponent = 0;
set(ax_comp, 'XTick', 1:3, 'XTickLabel', comp_labels, 'Color', 'w', 'FontSize', 10);
grid on; box on;
ylim([0, max(comp_vals) * 1.18]);
ylabel('Число вещественных умножений на символ');
title(sprintf('Сравнение вычислительной сложности (N_{fft} = %d, K = %d)', Nfft, K));
for idx_b = 1:length(comp_vals)
    text(idx_b, comp_vals(idx_b) + max(comp_vals) * 0.03, ...
        sprintf('%d (%.2fx)', comp_vals(idx_b), comp_vals(idx_b) / M_ofdm), ...
        'HorizontalAlignment', 'center', 'FontSize', 10, 'FontWeight', 'bold');
end
