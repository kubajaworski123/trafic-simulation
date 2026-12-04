function results = run_synthetic_estimation_test()
% RUN_SYNTHETIC_ESTIMATION_TEST Walidacja estymatora na danych syntetycznych.
% Symuluje lidera z trzema manewrami, generuje ruch followera zadanym modelem,
% a następnie estymuje parametry z samych położeń próbkowanych co 0.1 s.

    root = fileparts(mfilename('fullpath'));
    addpath(root);
    outDir = fullfile(root, 'wyniki', 'estymacja');
    if ~exist(outDir, 'dir'), mkdir(outDir); end

    rng(42, 'twister');
    h = 0.01;
    tFine = (0:h:55)';
    v0 = 20;
    dv = [12 14 12];
    starts = [5 20 36];
    vLeader = v0 * ones(size(tFine));
    for j = 1:numel(dv)
        [~, vPulse] = leader_profile(tFine, v0, dv(j), 4, 2, starts(j), 2, 0);
        vLeader = vLeader + (vPulse - v0);
    end
    xLeader = cumtrapz(tFine, vLeader);

    % gamma, mu, lambda, tau - celowo różne od punktów startowych estymatora
    % (żeby test sprawdzał, czy estymator znajduje parametry), a tau spoza
    % siatki 0.1 s, na której próbkowane są pomiary
    truth = [0.6, 1.3, 0.8, 0.85];
    d0 = 25;
    hDelay = truth(4);
    historyCount = floor(hDelay / h) + 2;
    xHistory = xLeader(1:historyCount) - d0;
    vHistory = vLeader(1:historyCount);
    [xFollower, ~] = heune_dde(h, xLeader, vLeader, xHistory, vHistory, ...
                               truth(1), truth(2), truth(3), truth(4), 0.5);

    % Odpowiadające plikom pomiarowym próbkowanie 0.1 s.
    sampleStride = 10;
    idx = 1:sampleStride:numel(tFine);
    tObs = tFine(idx);
    xFExact = xFollower(idx);
    xLExact = xLeader(idx);
    noiseLevels = [0, 0.02];
    rows = zeros(numel(noiseLevels), 13);
    fits = cell(numel(noiseLevels), 1);

    for j = 1:numel(noiseLevels)
        sigma = noiseLevels(j);
        xFMeasured = xFExact + sigma * randn(size(xFExact));
        xLMeasured = xLExact + sigma * randn(size(xLExact));
        fits{j} = estimate_following_parameters(tObs, xFMeasured, xLMeasured);
        f = fits{j};
        estimate = [f.gamma, f.mu, f.lambda, f.tau];
        absError = abs(estimate - truth);
        relErrorPct = 100 * absError ./ max(abs(truth), 1e-8);
        rows(j, :) = [sigma, truth, estimate, f.trajectoryRMSE, ...
                      f.accelerationRMSE, f.accelerationR2, mean(relErrorPct)];
    end

    results = array2table(rows, 'VariableNames', ...
        {'NoiseStd_m','TrueGamma','TrueMu','TrueLambda','TrueTau_s', ...
         'EstGamma','EstMu','EstLambda','EstTau_s','TrajectoryRMSE_m', ...
         'AccelerationRMSE','AccelerationR2','MeanRelativeParameterError_pct'});
    writetable(results, fullfile(outDir, 'synthetic_test.csv'));
    disp('Test estymacji na danych syntetycznych:');
    disp(results);

    fig = figure('Color', 'w', 'Position', [100 100 1000 700]);
    tiledlayout(numel(noiseLevels), 2);
    for j = 1:numel(noiseLevels)
        f = fits{j};
        nexttile;
        plot(f.time, f.followerPosition, 'b-', 'DisplayName', 'pozycja zmierzona');
        hold on;
        plot(f.trajectoryTime, f.simulatedFollowerPosition, 'r--', 'LineWidth', 1.2, ...
             'DisplayName', 'trajektoria modelu');
        grid on;
        ylabel('x_F [m]');
        title(sprintf('szum pozycji \\sigma = %.2f m, RMSE = %.3f m', ...
                      noiseLevels(j), f.trajectoryRMSE));
        legend('Location', 'best');

        nexttile;
        plot(f.observedAccelerationTime, f.observedAcceleration, 'k-', ...
             'DisplayName', 'przyspieszenie z pomiaru');
        hold on;
        plot(f.observedAccelerationTime, f.predictedAcceleration, 'r--', 'LineWidth', 1.2, ...
             'DisplayName', 'model po estymacji');
        grid on;
        ylabel('a_F [m/s^2]');
        title(sprintf('szum pozycji \\sigma = %.2f m, R^2 = %.3f', ...
                      noiseLevels(j), f.accelerationR2));
        legend('Location', 'best');
    end
    xlabel('t [s]');
    exportgraphics(fig, fullfile(outDir, 'synthetic_fit.png'), 'Resolution', 160);
end
