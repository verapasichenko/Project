function [tx, X, sym, bits_padded] = ofdm_tx(bits, N, Ncp)
% OFDM_TX  Передатчик базовой модели OFDM (общая часть итогового проекта).
%
%   [tx, X, sym, bits_padded] = ofdm_tx(bits)
%   [tx, X, sym, bits_padded] = ofdm_tx(bits, N, Ncp)
%
% Вход:
%   bits - вектор информационных битов (0/1)
%   N    - размер БПФ/ОБПФ (по умолчанию 64)
%   Ncp  - длина циклического префикса в отсчетах (по умолчанию 16)
%
% Выход:
%   tx          - временная последовательность OFDM-символов с CP (вектор-столбец)
%   X           - частотная матрица N x Nsym (до ОБПФ)
%   sym         - QPSK-символы (вектор-столбец), Es = 1
%   bits_padded - биты после дополнения нулями до целого числа OFDM-символов
%
% Параметры: 52 активных поднесущих k = -26..-1, 1..26, остальные нули,
% QPSK с Gray-кодированием, средняя энергия символа Es = 1,
% x = sqrt(N)*ifft(X), затем добавляется CP.

    if nargin < 2 || isempty(N),   N   = 64; end
    if nargin < 3 || isempty(Ncp), Ncp = 16; end

    bits = bits(:);

    % --- Активные поднесущие ---
    k_active = [-26:-1, 1:26];                 % 52 поднесущие данных
    Nact     = numel(k_active);                % 52
    idx      = mod(k_active, N) + 1;           % индексы в векторе БПФ MATLAB (1..N)

    % --- Дополнение битов до целого числа OFDM-символов ---
    bits_per_ofdm = 2 * Nact;                  % QPSK: 2 бита на поднесущую = 104
    Nsym   = ceil(numel(bits) / bits_per_ofdm);
    pad    = Nsym * bits_per_ofdm - numel(bits);
    bits_padded = [bits; zeros(pad, 1)];

    % --- QPSK-модуляция (Gray), Es = 1 ---
    b  = reshape(bits_padded, 2, []);          % пары битов
    sym = ((1 - 2*b(1,:)) + 1j*(1 - 2*b(2,:))) / sqrt(2);
    sym = sym(:);                              % |s|^2 = 1

    % --- Размещение на активных поднесущих ---
    S = reshape(sym, Nact, Nsym);              % каждый столбец - один OFDM-символ
    X = zeros(N, Nsym);
    X(idx, :) = S;

    % --- ОБПФ с нормировкой и добавление CP ---
    x = sqrt(N) * ifft(X, N, 1);               % N x Nsym
    x_cp = [x(end-Ncp+1:end, :); x];           % (N+Ncp) x Nsym

    % --- Последовательность разных OFDM-символов ---
    tx = x_cp(:);
end
