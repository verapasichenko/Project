%% main_base.m - общая часть итогового проекта: базовая модель OFDM
% Запуск: просто выполнить скрипт. Нужны ofdm_tx.m, ofdm_channel.m, ofdm_rx.m
% Communications Toolbox не требуется (используется erfc).

rng(1);

N = 64; Ncp = 16;
bits_per_ofdm = 104;

%% Проверка 1: без шума, канал A -> BER = 0
bits = randi([0 1], bits_per_ofdm * 100, 1);
[tx, X, sym, bits_p] = ofdm_tx(bits, N, Ncp);
[y, H] = ofdm_channel(tx, 'A', Inf, N);
bits_hat = ofdm_rx(y, N, Ncp);
fprintf('Канал A, без шума:  BER = %g\n', mean(bits_hat ~= bits_p));

%% Проверка 2: без шума, канал B + эквализация, CP = 16 -> BER = 0
[y, H] = ofdm_channel(tx, 'B', Inf, N);
bits_hat = ofdm_rx(y, N, Ncp, H);
fprintf('Канал B, без шума:  BER = %g\n', mean(bits_hat ~= bits_p));

%% BER от Eb/N0 (0:2:10 дБ): канал A, канал B, теория QPSK
EbN0_dB = 0:2:10;
max_err  = 100;        % остановка по 100 ошибкам
max_bits = 1e5;        % либо по 100 000 битов на точку
batch    = bits_per_ofdm * 100;

ber = zeros(2, numel(EbN0_dB));   % строка 1 - канал A, строка 2 - канал B
types = {'A', 'B'};

for t = 1:2
    for i = 1:numel(EbN0_dB)
        errs = 0; nb = 0;
        while errs < max_err && nb < max_bits
            n = min(batch, max_bits - nb);
            b = randi([0 1], n, 1);
            [tx, ~, ~, bp] = ofdm_tx(b, N, Ncp);
            [y, H] = ofdm_channel(tx, types{t}, EbN0_dB(i), N);
            if t == 1
                bh = ofdm_rx(y, N, Ncp);
            else
                bh = ofdm_rx(y, N, Ncp, H);
            end
            errs = errs + sum(bh(1:n) ~= b);
            nb   = nb + n;
        end
        ber(t, i) = errs / nb;
    end
end

% Теория для QPSK (Gray) в АБГШ: BER = Q(sqrt(2 Eb/N0)) = 0.5*erfc(sqrt(Eb/N0))
EbN0_th_dB = 0:0.5:10;
ber_th = 0.5 * erfc(sqrt(10.^(EbN0_th_dB / 10)));

figure;
semilogy(EbN0_th_dB, ber_th, 'k-', 'LineWidth', 1.5); hold on;
semilogy(EbN0_dB, ber(1,:), 'bo-', 'LineWidth', 1.2);
semilogy(EbN0_dB, ber(2,:), 'rs--', 'LineWidth', 1.2);
grid on;
xlabel('E_b/N_0, дБ'); ylabel('BER');
legend('Теория QPSK (АБГШ)', 'Канал A (АБГШ), симуляция', ...
       'Канал B (многолучевой + ZF), симуляция', 'Location', 'southwest');
title('OFDM, QPSK, N = 64, CP = 16');
ylim([1e-6 1]);

disp(table(EbN0_dB(:), ber(1,:).', ber(2,:).', ...
    'VariableNames', {'EbN0_dB', 'BER_A', 'BER_B'}));
