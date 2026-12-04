function [estimates, summary] = analyze_zen_traffic_data()
% ANALYZE_ZEN_TRAFFIC_DATA Estymuje parametry dla plikow Dane/car_01..car_33.csv.
% Wyniki zapisuje do wyniki/estymacja/estimates.csv i summary.csv.
% Każdy plik traktowany jest jako osobna para follower-leader.

    root = fileparts(mfilename('fullpath'));
    dataDir = fullfile(root, 'Dane');
    outDir = fullfile(root, 'wyniki', 'estymacja');
    if ~exist(outDir, 'dir'), mkdir(outDir); end

    nFiles = 33;
    ids = (1:nFiles)';
    nSamples = zeros(nFiles, 1);
    duration = nan(nFiles, 1);
    meanGap = nan(nFiles, 1);
    gamma = nan(nFiles, 1);
    mu = nan(nFiles, 1);
    lambda = nan(nFiles, 1);
    tau = nan(nFiles, 1);
    trajectoryRMSE = nan(nFiles, 1);
    accelRMSE = nan(nFiles, 1);
    accelR2 = nan(nFiles, 1);
    boundary = false(nFiles, 1);
    status = repmat({'nieprzetworzono'}, nFiles, 1);
    fits = cell(nFiles, 1);

    for k = 1:nFiles
        fileName = fullfile(dataDir, sprintf('car_%02d.csv', k));
        try
            T = readtable(fileName, 'Delimiter', ';');
            if ~all(ismember({'Time','Follower','Leader'}, T.Properties.VariableNames))
                error('Nieoczekiwane kolumny; oczekiwano Time, Follower, Leader.');
            end
            t = T.Time;
            xF = T.Follower;
            xL = T.Leader;
            finite = isfinite(t) & isfinite(xF) & isfinite(xL);
            t = t(finite); xF = xF(finite); xL = xL(finite);
            nSamples(k) = numel(t);
            if numel(t) < 30
                error('Za mało poprawnych próbek.');
            end
            duration(k) = max(t) - min(t);
            meanGap(k) = mean(xL - xF);
            fits{k} = estimate_following_parameters(t, xF, xL);
            f = fits{k};
            gamma(k) = f.gamma;
            mu(k) = f.mu;
            lambda(k) = f.lambda;
            tau(k) = f.tau;
            trajectoryRMSE(k) = f.trajectoryRMSE;
            accelRMSE(k) = f.accelerationRMSE;
            accelR2(k) = f.accelerationR2;
            boundary(k) = f.atParameterBoundary;
            status{k} = 'OK';
            fprintf('car_%02d: gamma=%.4g, mu=%.3f, lambda=%.3f, tau=%.3f s, trajRMSE=%.3f m\n', ...
                    k, gamma(k), mu(k), lambda(k), tau(k), trajectoryRMSE(k));
        catch ME
            status{k} = ['BLAD: ' ME.message];
            warning('Nie udało się przetworzyć %s: %s', fileName, ME.message);
        end
    end

    estimates = table(ids, nSamples, duration, meanGap, gamma, mu, lambda, tau, ...
                       trajectoryRMSE, accelRMSE, accelR2, boundary, status, ...
        'VariableNames', {'CarId','SampleCount','Duration_s','MeanGap_m', ...
                          'Gamma','Mu','Lambda','Tau_s','TrajectoryRMSE_m', ...
                          'AccelerationRMSE','AccelerationR2','AtParameterBoundary','Status'});
    writetable(estimates, fullfile(outDir, 'estimates.csv'));

    names = {'Gamma'; 'Mu'; 'Lambda'; 'Tau_s'};
    values = {gamma; mu; lambda; tau};
    nValid = zeros(4,1);
    meanValue = nan(4,1);
    medianValue = nan(4,1);
    stdValue = nan(4,1);
    iqrValue = nan(4,1);
    for j = 1:4
        x = values{j};
        x = x(isfinite(x));
        nValid(j) = numel(x);
        if ~isempty(x)
            meanValue(j) = mean(x);
            medianValue(j) = median(x);
            stdValue(j) = std(x);
            iqrValue(j) = percentile_linear(x, 75) - percentile_linear(x, 25);
        end
    end
    summary = table(names, nValid, meanValue, medianValue, stdValue, iqrValue, ...
        'VariableNames', {'Parameter','N','Mean','Median','Std','IQR'});
    writetable(summary, fullfile(outDir, 'summary.csv'));
    disp('Podsumowanie estymat (w tym dopasowania graniczne):');
    disp(summary);
    fprintf('Dopasowania graniczne: %d z %d poprawnych estymat.\n', ...
            sum(boundary & strcmp(status, 'OK')), sum(strcmp(status, 'OK')));

    % Rozkłady parametrów — przydatne do oceny typowych wartości i rozrzutu.
    fig = figure('Color', 'w', 'Position', [100 100 1100 800]);
    tiledlayout(2, 2);
    plotValues = {gamma, mu, lambda, tau};
    plotLabels = {'\gamma','\mu','\lambda','\tau [s]'};
    for j = 1:4
        nexttile;
        v = plotValues{j};
        v = v(isfinite(v));
        nBins = min(12, max(4, round(sqrt(numel(v)))));
        if ~isempty(v) && j == 1
            % gamma zmienia się o kilka rzędów wielkości, więc przedziały
            % histogramu i oś x są w skali logarytmicznej
            edges = logspace(floor(log10(min(v))), ceil(log10(max(v))), nBins + 1);
            histogram(v, edges);
            set(gca, 'XScale', 'log');
        elseif ~isempty(v)
            histogram(v, nBins);
        end
        grid on;
        xlabel(plotLabels{j});
        ylabel('liczba par');
        title(['Rozkład estymat: ' plotLabels{j}]);
    end
    exportgraphics(fig, fullfile(outDir, 'parameter_distributions.png'), 'Resolution', 160);

    % Diagnostyka najlepszego dopasowania; nie zastępuje walidacji niezależnej.
    validFits = find(~cellfun(@isempty, fits));
    validFits = validFits(isfinite(trajectoryRMSE(validFits)));
    if ~isempty(validFits)
        [~, localBest] = min(trajectoryRMSE(validFits));
        bestId = validFits(localBest);
        f = fits{bestId};
        fig = figure('Color', 'w', 'Position', [100 100 1000 900]);
        tiledlayout(3, 1);
        nexttile;
        plot(f.time, f.followerPosition, 'b-', 'DisplayName', 'pozycja zmierzona');
        hold on;
        plot(f.trajectoryTime, f.simulatedFollowerPosition, 'r--', 'LineWidth', 1.2, ...
             'DisplayName', 'trajektoria modelu');
        grid on;
        ylabel('x_F [m]');
        % "\_" - inaczej MATLAB zamienia "_" na indeks dolny (car_31 -> car₃1)
        title(sprintf('car\\_%02d: trajRMSE = %.3f m', bestId, f.trajectoryRMSE));
        legend('Location', 'best');
        nexttile;
        plot(f.observedAccelerationTime, f.observedAcceleration, 'k-', ...
             'DisplayName', 'przyspieszenie z pozycji');
        hold on;
        plot(f.observedAccelerationTime, f.predictedAcceleration, 'r--', 'LineWidth', 1.2, ...
             'DisplayName', 'przyspieszenie modelu');
        grid on;
        ylabel('a_F [m/s^2]');
        title(sprintf('diagnostyka przyspieszenia, R^2 = %.3f', f.accelerationR2));
        legend('Location', 'best');
        nexttile;
        scatter(f.observedAcceleration, f.predictedAcceleration, 12, 'filled');
        hold on;
        limits = [min([f.observedAcceleration; f.predictedAcceleration]), ...
                  max([f.observedAcceleration; f.predictedAcceleration])];
        plot(limits, limits, 'k--');
        grid on;
        xlabel('a_{pomiar} [m/s^2]');
        ylabel('a_{model} [m/s^2]');
        axis equal;
        exportgraphics(fig, fullfile(outDir, 'best_real_fit.png'), 'Resolution', 160);
    end
end

function q = percentile_linear(x, pct)
    x = sort(x(:));
    if numel(x) == 1
        q = x(1);
        return;
    end
    pos = 1 + (numel(x)-1) * pct / 100;
    lo = floor(pos);
    hi = ceil(pos);
    q = x(lo) + (pos-lo) * (x(hi)-x(lo));
end
