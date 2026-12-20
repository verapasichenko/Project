function [bits_hat, Xhat] = ofdm_rx(rx, N, Ncp, H)
% OFDM_RX  Приемник базовой модели OFDM.
%
%   [bits_hat, Xhat] = ofdm_rx(rx, N, Ncp)      % без эквализации (канал A)
%   [bits_hat, Xhat] = ofdm_rx(rx, N, Ncp, H)   % ZF-эквализация Y./H (канал B)
%
% Шаги: удаление CP -> Y = fft(y)/sqrt(N) -> деление на H (если задан)
%       -> выделение 52 активных поднесущих -> жесткое решение QPSK.
%
% Выход:
%   bits_hat - восстановленные биты (вектор-столбец)
%   Xhat     - принятые (эквализованные) QPSK-символы на активных поднесущих

    k_active = [-26:-1, 1:26];
    idx = mod(k_active, N) + 1;

    L    = N + Ncp;
    Nsym = floor(numel(rx) / L);
    r    = reshape(rx(1:Nsym*L), L, Nsym);
    r    = r(Ncp+1:end, :);                  % удаляем CP

    Y = fft(r, N, 1) / sqrt(N);

    if nargin >= 4 && ~isempty(H)
        Y = Y ./ repmat(H(:), 1, Nsym);      % Y[k]/H[k]
    end

    Xhat = Y(idx, :);
    Xhat = Xhat(:);

    % Обратное Gray-отображение: Re<0 -> бит 1, Im<0 -> бит 1
    b1 = double(real(Xhat) < 0);
    b2 = double(imag(Xhat) < 0);
    bits_hat = reshape([b1.'; b2.'], [], 1);
end
