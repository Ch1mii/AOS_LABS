clc; clear; close all;
%% 1. Конфигурация параметров
cfg = struct('N', 512, 'G', 106, 'L', 300, 'K', [2 3 4], 'kB', 4, 'M', 16, ...
    'cp', 64, 'nSymPsd', 200, 'nSymBer', 100, 'nFrames', 40, ...
    'ebNo', 0:13, 'psdWin', 1024, 'psdNfft', 4096);
rng(42);

nFbmcB = cfg.kB * cfg.L / 2;
nOfdmB = cfg.kB * cfg.L;
nK     = numel(cfg.K);
cols   = {'#0072BD', '#D95319', '#EDB120'};
kLeg   = arrayfun(@(k) sprintf('K = %d', k), cfg.K, 'UniformOutput', false);

fprintf('Лабораторная работа №5 \n');

%% 2. Исследование 1: Импульсная и частотная характеристики фильтра PHYDYAS
flts = arrayfun(@(K) phydyas(K, cfg.N), cfg.K);

figure('Name', 'PHYDYAS: Импульсная характеристика', 'NumberTitle', 'off'); hold on;
for k = 1:nK, plot(flts(k).u, flts(k).g, 'LineWidth', 1.6, 'Color', cols{k}); end
grid on; xlim([-1 1]); ylim([-1 5.5]);
xlabel('Нормированное время t / (KT/2)'); ylabel('g(t)');
title('Импульсная характеристика фильтра-прототипа PHYDYAS'); legend(kLeg, 'Location', 'northeast');

figure('Name', 'PHYDYAS: Частотная характеристика', 'NumberTitle', 'off'); hold on;
for k = 1:nK, plot(flts(k).f, flts(k).H_dB, 'LineWidth', 1.4, 'Color', cols{k}); end
grid on; xlim([-0.5 0.5]); ylim([-80 5]);
xlabel('Нормированная частота f / Fs'); ylabel('|G(f)|, дБ');
title('Частотная характеристика фильтра-прототипа PHYDYAS'); legend(kLeg, 'Location', 'northeast');

%% 3. Исследование 2: СПМ сигналов OFDM и FBMC-OQAM
bandHalf = cfg.L / (2 * cfg.N);
[psdO, fP] = calcPsd(ofdmMod(randi([0 1], nOfdmB, cfg.nSymPsd/2), cfg), cfg.psdWin, cfg.psdNfft, bandHalf);
oobMask = abs(fP) >= (bandHalf + 0.05);
oobO = mean(psdO(oobMask));

psdF = zeros(numel(fP), nK); oobF = zeros(1, nK);
for k = 1:nK
    K = cfg.K(k); KF = K * cfg.N;
    txF = fbmcMod(randi([0 1], nFbmcB, cfg.nSymPsd), cfg, K);
    [psdF(:, k), ~] = calcPsd(txF(KF+1 : end-KF), cfg.psdWin, cfg.psdNfft, bandHalf);
    oobF(k) = mean(psdF(oobMask, k));
end

figure('Name', 'СПМ: OFDM и FBMC-OQAM', 'NumberTitle', 'off');
plot(fP, psdO, 'Color', '#7E2F8E', 'LineWidth', 1.3); hold on;
for k = 1:nK, plot(fP, psdF(:, k), 'Color', cols{k}, 'LineWidth', 1.5); end
grid on; xlim([-0.5 0.5]); ylim([-120 5]);
xlabel('Нормированная частота f / Fs'); ylabel('Нормированная СПМ, дБ');
title('Спектральная плотность мощности OFDM и FBMC-OQAM');
legend([{'OFDM'}, arrayfun(@(k) sprintf('FBMC-OQAM (K = %d)', k), cfg.K, 'UniformOutput', false)], ...
    'Location', 'south');

%% 4. Исследование 3: Помехоустойчивость в канале с АБГШ (BER vs Eb/N0)
nSnr = numel(cfg.ebNo);
berO = zeros(1, nSnr); berF = zeros(nK, nSnr);
berTh = berawgn(cfg.ebNo, 'qam', cfg.M);

tSim = tic;
for s = 1:nSnr
    eb = cfg.ebNo(s); errO = 0; totO = 0; errF = zeros(nK, 1); totF = zeros(nK, 1);
    for fr = 1:cfg.nFrames
        b = randi([0 1], nOfdmB, cfg.nSymBer/2);
        rxB = ofdmDemod(addAwgn(ofdmMod(b, cfg), eb, cfg.M, cfg.N), cfg, cfg.nSymBer/2);
        errO = errO + sum(b(:) ~= rxB(:)); totO = totO + numel(b);

        b = randi([0 1], nFbmcB, cfg.nSymBer);
        for k = 1:nK
            K = cfg.K(k);
            rxB = fbmcDemod(addAwgn(fbmcMod(b, cfg, K), eb, cfg.M, cfg.N), cfg, K, cfg.nSymBer);
            errF(k) = errF(k) + sum(b(:) ~= rxB(:)); totF(k) = totF(k) + numel(b);
        end
    end
    berO(s) = errO / totO; berF(:, s) = errF ./ totF;
end


mrk = {'-s', '-^', '-d'};
figure('Name', 'Помехоустойчивость: BER в АБГШ', 'NumberTitle', 'off');
semilogy(cfg.ebNo, berTh, 'k--', 'LineWidth', 1.8); hold on;
semilogy(cfg.ebNo, max(berO, 1e-7), 'o-', 'Color', '#7E2F8E', 'LineWidth', 1.5, 'MarkerSize', 6);
for k = 1:nK
    semilogy(cfg.ebNo, max(berF(k, :), 1e-7), mrk{k}, 'Color', cols{k}, 'LineWidth', 1.4, 'MarkerSize', 6);
end
grid on; xlim([cfg.ebNo(1) cfg.ebNo(end)]); ylim([1e-5 1]);
xlabel('E_b / N_0, дБ'); ylabel('BER');
title('Помехоустойчивость FBMC-OQAM и OFDM (16-QAM) в канале с АБГШ');
legend([{'Теория (16-QAM, АБГШ)', sprintf('CP-OFDM (CP=%d)', cfg.cp)}, ...
    arrayfun(@(k) sprintf('FBMC-OQAM (K = %d)', k), cfg.K, 'UniformOutput', false)], 'Location', 'southwest');
%% 
function flt = phydyas(K, N)
    P_tab = {sqrt(2)/2, [0.91143783 0.41143783], [0.97195983 sqrt(2)/2 0.23514695]};
    P = P_tab{K - 1};
    flt.Hk = [fliplr(P) 1 P];
    flt.u  = linspace(-1, 1, K * N);
    flt.g  = 1 + 2 * (P * cos(pi * (1:K-1).' * flt.u));
    nfft   = 8192;
    G      = fftshift(fft(flt.g, nfft));
    flt.H_dB = 20 * log10(abs(G) / max(abs(G)) + 1e-12);
    flt.f  = (-nfft/2 : nfft/2 - 1) / nfft;
end

function tx = fbmcMod(bits, cfg, K)
    flt = phydyas(K, cfg.N); KF = K * cfg.N; halfN = cfg.N / 2; nS = size(bits, 2);
    q   = qammod(bits, cfg.M, 'InputType', 'bit', 'UnitAveragePower', true);
    sc  = complex(zeros(cfg.L, nS)); o = 1:2:nS; e = 2:2:nS;
    sc(1:2:end, o) = real(q(:, o)); sc(2:2:end, o) = 1i * imag(q(:, o));
    if ~isempty(e), sc(1:2:end, e) = 1i * imag(q(:, e)); sc(2:2:end, e) = real(q(:, e)); end
    up = complex(zeros(K * cfg.L, nS)); up(1:K:end, :) = sc;
    gp = zeros(cfg.G * K, nS);
    Xf = filter(flt.Hk, 1, [gp; up; gp], [], 1);
    txM = fftshift(ifft(ifftshift([Xf(K:end, :); zeros(K-1, nS)], 1), KF, 1), 1);
    tx = complex(zeros(KF + (nS - 1) * halfN, 1));
    for i = 1:nS, idx = (i-1)*halfN + (1:KF); tx(idx) = tx(idx) + txM(:, i); end
end

function bits = fbmcDemod(rx, cfg, K, nS)
    flt = phydyas(K, cfg.N); KF = K * cfg.N; halfN = cfg.N / 2;
    rxf = fftshift(fft(fftshift(rx((1:KF).' + (0:nS-1) * halfN), 1), KF, 1), 1);
    mf  = filter(flt.Hk, 1, rxf, [], 1);
    mf  = [mf(K:end, :); zeros(K-1, nS)];
    act = mf(cfg.G*K + 1 : end - cfg.G*K, :);
    q   = complex(zeros(cfg.L/2, nS)); o = 1:2:nS; e = 2:2:nS;
    q(:, o) = complex(real(act(1:2*K:end, o)), imag(act(K+1:2*K:end, o))) / K;
    if ~isempty(e), q(:, e) = complex(real(act(K+1:2*K:end, e)), imag(act(1:2*K:end, e))) / K; end
    bits = qamdemod(q, cfg.M, 'OutputType', 'bit', 'UnitAveragePower', true);
end

function tx = ofdmMod(bits, cfg)
    gp = zeros(cfg.G, size(bits, 2));
    t  = ifft(ifftshift([gp; qammod(bits, cfg.M, 'InputType', 'bit', 'UnitAveragePower', true); gp], 1), cfg.N, 1);
    tx = reshape([t(end-cfg.cp+1:end, :); t], [], 1);
end

function bits = ofdmDemod(rx, cfg, nS)
    r  = reshape(rx, cfg.N + cfg.cp, nS);
    rf = fftshift(fft(r(cfg.cp+1:end, :), cfg.N, 1), 1);
    bits = qamdemod(rf(cfg.G+1:end-cfg.G, :), cfg.M, 'OutputType', 'bit', 'UnitAveragePower', true);
end

function rx = addAwgn(sig, ebNoDb, M, N)
    Eb = mean(abs(qammod(0:M-1, M, 'UnitAveragePower', true)).^2) / log2(M) / N;
    N0 = Eb / 10^(ebNoDb / 10);
    rx = sig + sqrt(N0 / 2) * (randn(size(sig)) + 1j * randn(size(sig)));
end

function [psdDb, f] = calcPsd(sig, wLen, nfft, bandHalf)
    [pxx, f] = pwelch(sig, blackmanharris(wLen), wLen/2, nfft, 1, 'centered');
    raw   = 10 * log10(pxx + 1e-18);
    psdDb = raw - median(raw(abs(f) <= 0.8 * bandHalf));
end
