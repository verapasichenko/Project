%% Вариант 5. Снижение пик-фактора OFDM
rng(1);

%% 1. Параметры
N = 64;
L = 4;
Nfft = N * L;
Nsym = 3000;
SNR_dB = 8;

thresholds = [Inf, 1.5, 2, 2.5];
names = {'Без ограничения', 'A = 1.5', 'A = 2', 'A = 2.5'};

k = [-26:-1, 1:26];
idx = mod(k, Nfft) + 1;
Nact = length(k);

%% 2. Генерация QPSK
bits = randi([0 1], 2*Nact, Nsym);

S = ((1-2*bits(1:2:end,:)) + 1j*(1-2*bits(2:2:end,:))) / sqrt(2);

%% 3. Передискретизация
XL = zeros(Nfft, Nsym);
XL(idx,:) = S;

x = L * sqrt(N) * ifft(XL, Nfft, 1);

Pavg = mean(abs(x).^2, 1);

%% 4. Подготовка результатов
PAPR = zeros(4, Nsym);
EVM = zeros(4, 1);
BER = zeros(4, 1);
PAPR_001 = zeros(4, 1);

N0 = 1 / 10^(SNR_dB/10);

noise = sqrt(N0/2) * (randn(Nact, Nsym) + 1j*randn(Nact, Nsym));

%% 5. Исследование четырёх режимов
for m = 1:4

xc = x;

% Ограничение амплитуды
if isfinite(thresholds(m))

    A = thresholds(m) * sqrt(Pavg);

    mask = abs(xc) > A;

    scale = A ./ max(abs(xc), eps);

    xc(mask) = xc(mask) .* scale(mask);

end

% Расчёт PAPR
PAPR(m,:) = 10*log10(max(abs(xc).^2,[],1) ./ mean(abs(xc).^2,1));

% PAPR при CCDF = 0.01
sorted_papr = sort(PAPR(m,:));
q = ceil(0.99*Nsym);
PAPR_001(m) = sorted_papr(q);

% Обратное БПФ и извлечение тонов
Y = fft(xc, Nfft, 1) / (L*sqrt(N));

Shat = Y(idx,:);

% EVM без шума, %
EVM(m) = 100 * sqrt(sum(abs(Shat(:)-S(:)).^2) / sum(abs(S(:)).^2));

% Добавление комплексного шума

R = Shat + noise;

% Демодуляция QPSK
bits_hat = zeros(size(bits));

bits_hat(1:2:end,:) = real(R) < 0;
bits_hat(2:2:end,:) = imag(R) < 0;

% Расчёт BER
BER(m) = mean(bits_hat(:) ~= bits(:));
end

%% 6. Построение CCDF
figure;
hold on;
grid on;

z = 0:0.05:15;

styles = {'k-', 'b-', 'r--', 'm-.'};

for m = 1:4

ccdf = zeros(size(z));

for i = 1:length(z)
    ccdf(i) = mean(PAPR(m,:) > z(i));
end

% Нулевые значения не отображаются
ccdf(ccdf == 0) = NaN;

semilogy(z, ccdf, styles{m},'LineWidth', 1.8);
end

yline(0.01, 'k:', 'CCDF = 0.01');

xlabel('PAPR, dB');
ylabel('CCDF');
title('OFDM: влияние ограничения амплитуды');

set(gca, 'YScale', 'log')
names_plot = {'Без ограничения', 'A/\surdP_{avg} = 1.5', 'A/\surdP_{avg} = 2', 'A/\surdP_{avg} = 2.5'};
legend(names_plot, 'Location', 'southwest');
ylim([1e-4 1]);
xlim([2 14]);

%% 7. Итоговая таблица
Results = table(names', PAPR_001, EVM, BER, ...
'VariableNames', {'Mode','PAPR_dB','EVM_percent','BER'});

disp(Results);

%% 8. Выбор оптимального порога
valid = find(EVM(2:4) <= 10) + 1;

if isempty(valid)

fprintf(['Нет порога ограничения, ''удовлетворяющего EVM <= 10%%.\n']);
else

[~, j] = min(PAPR_001(valid));
best = valid(j);

fprintf('Оптимальный порог: %.1f\n', thresholds(best));

fprintf('PAPR = %.3f dB\n', PAPR_001(best));
fprintf('EVM = %.3f %%\n', EVM(best));
fprintf('BER = %.6f\n', BER(best));
end