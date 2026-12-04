function fit = estimate_following_parameters(t, xF, xL, options)
% ESTIMATE_FOLLOWING_PARAMETERS Estymuje gamma, mu, lambda i tau z xF(t), xL(t).
% Estymacja minimalizuje odporny błąd przyspieszenia:
%   aF(t) = gamma*vF(t)^mu*(vL(t-tau)-vF(t-tau))/(xL(t-tau)-xF(t-tau))^lambda.
% Pochodne są wyznaczane z wygładzonych położeń. Optymalizacja używa
% fminsearch, dlatego funkcja nie wymaga Optimization Toolbox.
%
% Wejście: t, xF, xL - wektory pomiarów; options (opcjonalnie) - pola:
%   SmoothWindow - nieparzyste okno wygładzania, domyślnie 11 próbek
%   TauMax       - górna granica tau [s], domyślnie 2.5 s
%   Starts       - liczba punktów startowych, domyślnie 3
%
% Wyjście: struktura fit zawiera estymaty, błędy dopasowania i przebiegi.

    if nargin < 4 || isempty(options)
        options = struct();
    end
    if ~isfield(options, 'SmoothWindow'), options.SmoothWindow = 11; end
    if ~isfield(options, 'TauMax'),       options.TauMax = 2.5; end
    if ~isfield(options, 'Starts'),       options.Starts = 3; end

    t = double(t(:));
    xF = double(xF(:));
    xL = double(xL(:));
    if numel(t) ~= numel(xF) || numel(t) ~= numel(xL)
        error('t, xF i xL muszą mieć tę samą liczbę elementów.');
    end
    good = isfinite(t) & isfinite(xF) & isfinite(xL);
    t = t(good); xF = xF(good); xL = xL(good);
    [t, order] = sort(t);
    xF = xF(order); xL = xL(order);
    [t, uniqueIdx] = unique(t, 'stable');
    xF = xF(uniqueIdx); xL = xL(uniqueIdx);
    if numel(t) < 30 || any(diff(t) <= 0)
        error('Potrzeba co najmniej 30 różnych, uporządkowanych próbek.');
    end

    dt = median(diff(t));
    if any(abs(diff(t) - dt) > max(1e-8, 0.02 * dt))
        tq = (t(1):dt:t(end))';
        if tq(end) < t(end) - 0.25 * dt
            tq(end+1, 1) = t(end);
        end
        xF = interp1(t, xF, tq, 'linear');
        xL = interp1(t, xL, tq, 'linear');
        t = tq;
        dt = median(diff(t));
    end

    window = max(5, round(options.SmoothWindow));
    if mod(window, 2) == 0, window = window + 1; end
    window = min(window, numel(t) - mod(numel(t) + 1, 2));
    if mod(window, 2) == 0, window = window - 1; end
    if window < 5
        error('Za mało próbek do wygładzenia sygnału.');
    end

    xFs = smoothdata(xF, 'sgolay', window);
    xLs = smoothdata(xL, 'sgolay', window);
    vF = smoothdata(gradient(xFs, t), 'sgolay', window);
    vL = smoothdata(gradient(xLs, t), 'sgolay', window);
    aF = smoothdata(gradient(vF, t), 'sgolay', window);

    tauMin = max(0.05, 0.5 * dt);
    tauMax = min(options.TauMax, 0.35 * (t(end) - t(1)));
    if tauMax <= tauMin
        error('Długość pomiaru jest zbyt mała dla zadanego zakresu opóźnienia.');
    end

    edge = (window - 1) / 2;
    valid = t >= t(1) + tauMax + edge * dt & ...
            t <= t(end) - edge * dt;
    tv = t(valid);
    av = aF(valid);
    vfNow = vF(valid);
    if numel(tv) < 20
        error('Po odrzuceniu brzegów pozostało zbyt mało próbek.');
    end
    scaleA = max(median(abs(av - median(av))), 0.03);

    % Transformacja wymusza fizycznie dopuszczalne zakresy parametrów.
    gammaMin = 1e-4;
    gammaMax = 1e4;
    starts = [1.0, 1.0, 1.0, min(0.8, 0.8*tauMax); ...
              0.2, 0.5, 0.5, min(0.4, 0.6*tauMax); ...
              5.0, 1.5, 1.5, min(1.5, 0.9*tauMax)];
    nStarts = min(max(1, round(options.Starts)), size(starts, 1));
    opt = optimset('Display', 'off', 'MaxIter', 1200, ...
                   'MaxFunEvals', 3000, 'TolX', 1e-6, 'TolFun', 1e-8);
    bestLoss = Inf;
    bestP = [NaN NaN NaN NaN];

    for k = 1:nStarts
        p0 = starts(k, :);
        p0(4) = min(max(p0(4), tauMin + 1e-5), tauMax - 1e-5);
        z0 = [log(max(1e-6, (log(p0(1)) - log(gammaMin)) / ...
                          (log(gammaMax) - log(p0(1))))); ...
              inv_fraction(p0(2)/3); inv_fraction(p0(3)/3); ...
              inv_fraction((p0(4)-tauMin)/(tauMax-tauMin))];
        objective = @(z) acceleration_loss(z, tv, av, vfNow, t, vF, vL, xFs, xLs, ...
                                           scaleA, tauMin, tauMax);
        [z, loss] = fminsearch(objective, z0, opt);
        if isfinite(loss) && loss < bestLoss
            bestLoss = loss;
            bestP = decode_parameters(z, tauMin, tauMax, gammaMin, gammaMax);
        end
    end

    if any(~isfinite(bestP))
        error('Optymalizacja nie znalazła poprawnego zestawu parametrów.');
    end
    tau = bestP(4);
    vFdelay = interp1(t, vF, tv - tau, 'linear');
    vLdelay = interp1(t, vL, tv - tau, 'linear');
    xFdelay = interp1(t, xFs, tv - tau, 'linear');
    xLdelay = interp1(t, xLs, tv - tau, 'linear');
    gap = xLdelay - xFdelay;
    predicted = bestP(1) .* max(vfNow, 0.1).^bestP(2) .* ...
                (vLdelay - vFdelay) ./ max(gap, 0.1).^bestP(3);
    residual = av - predicted;
    rmse = sqrt(mean(residual.^2));
    denom = sum((av - mean(av)).^2);
    if denom > 0
        rSquared = 1 - sum(residual.^2) / denom;
    else
        rSquared = NaN;
    end

    fit.gamma = bestP(1);
    fit.mu = bestP(2);
    fit.lambda = bestP(3);
    fit.tau = bestP(4);
    fit.accelerationRMSE = rmse;
    fit.accelerationR2 = rSquared;
    fit.robustObjective = bestLoss;
    fit.time = t;
    fit.followerPosition = xF;
    fit.leaderPosition = xL;
    fit.observedAccelerationTime = tv;
    fit.observedAcceleration = av;
    fit.predictedAcceleration = predicted;
    fit.accelerationResidual = residual;
    fit.validSamples = numel(tv);
    fit.sampleInterval = dt;
    fit.smoothingWindow = window;
    fit.tauBounds = [tauMin tauMax];
    fit.atParameterBoundary = bestP(2) < 0.02 || bestP(2) > 2.98 || ...
                              bestP(3) < 0.02 || bestP(3) > 2.98 || ...
                              bestP(4) < tauMin + 0.02*(tauMax-tauMin) || ...
                              bestP(4) > tauMax - 0.02*(tauMax-tauMin);
end

function loss = acceleration_loss(z, tv, av, vfNow, t, vF, vL, xF, xL, scaleA, tauMin, tauMax)
    p = decode_parameters(z, tauMin, tauMax, 1e-4, 1e4);
    tau = p(4);
    vFd = interp1(t, vF, tv - tau, 'linear');
    vLd = interp1(t, vL, tv - tau, 'linear');
    xFd = interp1(t, xF, tv - tau, 'linear');
    xLd = interp1(t, xL, tv - tau, 'linear');
    gap = xLd - xFd;
    if any(~isfinite(gap)) || any(gap <= 0) || any(~isfinite(vFd)) || any(~isfinite(vLd))
        loss = realmax('double') / 1e100;
        return;
    end
    model = p(1) .* max(vfNow, 0.1).^p(2) .* (vLd-vFd) ./ max(gap,0.1).^p(3);
    r = (av - model) ./ scaleA;
    if any(~isfinite(r)) || max(abs(r)) > 1e8
        loss = realmax('double') / 1e100;
        return;
    end
    % Funkcja Hubera ogranicza wpływ pojedynczych błędów pomiaru.
    delta = 2.0;
    absr = abs(r);
    rho = 0.5 .* r.^2;
    large = absr > delta;
    rho(large) = delta .* (absr(large) - 0.5*delta);
    loss = mean(rho);
end

function p = decode_parameters(z, tauMin, tauMax, gammaMin, gammaMax)
    s = 1 ./ (1 + exp(-max(-30, min(30, z))));
    p = [exp(log(gammaMin) + s(1)*(log(gammaMax)-log(gammaMin))), ...
         3*s(2), 3*s(3), tauMin + s(4)*(tauMax-tauMin)];
end

function z = inv_fraction(s)
    s = min(max(s, 1e-5), 1-1e-5);
    z = log(s/(1-s));
end
