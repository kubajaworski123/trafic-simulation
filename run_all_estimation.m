function run_all_estimation()
% RUN_ALL_ESTIMATION Uruchamia walidację syntetyczną i analizę danych Zen.
% Wymaga MATLAB-a z funkcjami bazowymi; nie wymaga Optimization Toolbox.

    root = fileparts(mfilename('fullpath'));
    addpath(root);
    run_synthetic_estimation_test();
    analyze_zen_traffic_data();
    fprintf('\nGotowe. Wyniki zapisano w: %s\n', fullfile(root, 'wyniki', 'estymacja'));
end
