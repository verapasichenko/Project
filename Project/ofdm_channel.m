function [y, H, h] = ofdm_channel(tx, type, EbN0_dB, N)
% OFDM_CHANNEL  Канал A (АБГШ) или канал B (многолучевой + АБГШ).
%
%   [y, H, h] = ofdm_channel(tx, 'A', EbN0_dB)
%   [y, H, h] = ofdm_channel(tx, 'B', EbN0_dB, N)
%
%   EbN0_dB = Inf -> без шума.
%
% Нормировка шума: Es = 1 на поднесущую, QPSK => Eb = Es/2.
% Дисперсия комплексного шума на отсчет sigma2 = N0 = 1/(2*Eb/N0).
% Приемник использует унитарное БПФ (fft/sqrt(N)), поэтому шум на каждой
% поднесущей также имеет дисперсию N0. Потери на CP и нулевые поднесущие
% в Eb/N0 не учитываются (стандартное допущение базовой модели).
%
% Канал B: задержки [0 3 8] отсчетов, коэффициенты [1 0.5 0.25],
% нормированные на единичную суммарную мощность.

    if nargin < 4, N = 64; end
    tx = tx(:);
    h = 1;                                   % канал A: единичный отклик

    if upper(type) == 'B'
        delays = [0 3 8];
        coefs  = [1 0.5 0.25];
        coefs  = coefs / norm(coefs);        % sum(|h|^2) = 1
        h = zeros(max(delays) + 1, 1);
        h(delays + 1) = coefs;
        y = conv(tx, h);
        y = y(1:numel(tx));                  % хвост свертки отбрасываем
    else
        y = tx;
    end

    H = fft(h, N);                           % частотный отклик H = fft(h, N)

    if isfinite(EbN0_dB)
        EbN0   = 10^(EbN0_dB / 10);
        sigma2 = 1 / (2 * EbN0);
        noise  = sqrt(sigma2 / 2) * (randn(size(y)) + 1j * randn(size(y)));
        y = y + noise;
    end
end
