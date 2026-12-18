clear; clc; close all;


c = 343; % Air speed [m/s]
fs = 100e3; % Sampling freqency [Hz] for now arbitray. since we sample up to 20kHz? because of samepling we should have it at least be 2x as much.
burst_len = 0.01; 

% microphones
%a=1; % Set length from origin to other mics



%True sources for intitial testing x,y,z,freq[Hz] 
% (We could add some 3d matrix loop later to test thousends of positions)
% Trying to get a dense grid with coordinates ranging from [-2.5,2.5]

%grid_range = -2.5:0.2:2.5; %Uncomment for more extensive(but slower)
%testing
%Freq_range = [10, 50, 100, 200, 500, 750, 1000, 1500, 3000, 5000, 7500, 10000, 12500, 15000, 17500, 20000];
a_range = [0.1, 0.5, 1]; %Check 3 diffrent values for a
grid_range = -5:0.5:5;
Freq_range = [100, 500, 1000, 3000, 5000, 7500, 10000, 15000, 20000]; 
[x_grid, y_grid, z_grid, F_grid] = ndgrid(grid_range, grid_range, grid_range, Freq_range);

basePositions = [x_grid(:), y_grid(:), z_grid(:), F_grid(:)];

% Simulate


for i = 1:length(a_range) %loop though
    a= a_range(i);
    d = sqrt(3)*a; % distandce from M1(origin) to all other mics
    mics = get_mics2(a);

    testPositions = basePositions;
    % Skip points sitting on/too close to any mic
    for m = 1:size(mics, 1)
        dist = sqrt(sum((testPositions(:,1:3) - mics(m,:)).^2, 2));
        testPositions(dist < 0.2, :) = [];
    end

    max_source_dist = max(sqrt(sum(testPositions(:, 1:3).^2, 2)));
    max_mic_dist = max(sqrt(sum(mics.^2, 2)));
    t_max     = (max_source_dist + max_mic_dist) / c + burst_len;
    t = (0 : 1/fs : t_max)';% Increase if we put mics very far away

    %preallocate for speed
    n       = size(testPositions, 1);
    est_pos = zeros(n, 3);
    err_m   = zeros(n, 1);
   

    for j = 1:n
        p_true = testPositions(j, 1:3);
        freq   = testPositions(j, 4);
    
        sigs   = sim_sigs(p_true, freq, mics, c, burst_len,t);
        dt     = est_TDOA(sigs, mics, c, fs, d);
        p_est  = localise_sound_source(dt, mics, c);
    
        est_pos(j, :) = p_est;
        err_m(j)      = norm(p_est - p_true);
    end
    %save data for every a
    T = table();
    T.a      = (a*ones(n,1)); % make sure it has the same height n as the rest of the table
    T.x      = testPositions(:, 1);
    T.y      = testPositions(:, 2);
    T.z      = testPositions(:, 3);
    T.freq   = testPositions(:, 4);
    T.x_est  = est_pos(:, 1);
    T.y_est  = est_pos(:, 2);
    T.z_est  = est_pos(:, 3);
    T.err_mm = err_m * 1000;

    data{i} = T;
    fprintf('a = %.2f done', a);
end


%% Plot(run this first! to check if it worked correctly)
clc;
results = vertcat(data{:});

disp(head(results, 10)); % Prints first 10 rows of the data
%% Plot 1 Mean error vs Freq
figure; hold on; grid on;

for i = 1:length(a_range)
    T = data{i};
    T = T(isfinite(T.err_mm), :);   % Skip any NaN points This has to do with small RCOND values we might have made in localise_sound_source
    G = groupsummary(T, 'freq', 'mean', 'err_mm');

    plot(G.freq, G.mean_err_mm, '-o', 'LineWidth', 2, 'DisplayName', sprintf('a = %.1f m', a_range(i)));
end

% set(gca, 'XScale', 'log'); % to set it to log is more spread out
xlabel('Frequency [Hz]');
ylabel('Mean error [mm]');
title('Mean error vs. frequency');
legend('Location', 'best');

%% Plot 2: Mean error vs. dist
results.source_dist = sqrt(results.x.^2 + results.y.^2 + results.z.^2);

figure;
tl = tiledlayout('flow');

for f = 1:length(Freq_range)
    nexttile;
    hold on; grid on;

    for i = 1:length(a_range)
        filtered_results = results(results.a == a_range(i) & results.freq == Freq_range(f) & isfinite(results.err_mm), :);
        filtered_results.r_bin = round(filtered_results.source_dist * 2) / 2;

        G = groupsummary(filtered_results, 'r_bin', 'mean', 'err_mm');

        plot(G.r_bin, G.mean_err_mm, '-o', 'LineWidth', 1.2, ...
            'DisplayName', sprintf('a = %.1f m', a_range(i)));
    end

    title(sprintf('%d Hz', Freq_range(f)));
end

xlabel(tl, 'Distance from origin [m]');
ylabel(tl, 'Mean error [mm]');
title(tl, 'Mean error vs. distance');

lg = legend;
lg.Layout.Tile = 'east';



%% (legacy) small scale test simulation
% sources = [
%     0.30,  0.35, -0.20,   400;   
%     0.80, -0.50,  0.40,   400;   
%     1.80,  1.20,  1.15,   400;
%     1.00,  0.60,  0.40,  1500;
% ];

%Simulate
% 
% n       = size(sources, 1);
% est_pos = zeros(n, 3);   
% err_m   = zeros(n, 1);
% 
% for i = 1:n
%     p_true = sources(i, 1:3);
%     freq   = sources(i, 4);
% 
%     sigs   = sim_sigs(p_true, freq, mics, c, fs, burst_len);
%     dt     = est_TDOA(sigs, mics, c, fs, d);
%     p_est  = localise_sound_source(dt, mics, c);
% 
%     est_pos(i, :) = p_est;
%     err_m(i)      = norm(p_est - p_true);
% end
% 
% 
% %% Plot
% results = table( ...
%     sources(:,1), sources(:,2), sources(:,3), sources(:,4), ...
%     est_pos(:,1), est_pos(:,2), est_pos(:,3), err_m * 1000, ...
%     'VariableNames', {'x', 'y', 'z', 'freq', 'x_est', 'y_est', 'z_est', 'err_mm'}...
%     );
% 
% disp(head(results, 10)); % Prints first 10 rows of the data 


%% Helper functions

% Tetrahedron
function mics = get_mics2(a)
    mics = [
        0,      0,      0;       %M1
        a,      a,      a;       %M2
        a,      -a,    -a;       %M3   
       -a,      a,     -a;       %M4
        -a,     -a,     a;       %M5
    ];
end

% signal genration
function sigs = sim_sigs(p_true, freq, mics, c, burst_len, t)
    delays = sqrt(sum((p_true - mics).^2, 2)) / c; % D=||mi - p||
    %time
    
    n = size(mics, 1);
    sigs = zeros(length(t), n);

    %Create a "local time scale" for every mic then simulate a signal we
    %can later compare to other mics
    for m = 1:n
        t_local = t - delays(m); 
        sigs(:, m) = sin(2*pi*freq * t_local) .* (t_local >= 0 & t_local < burst_len);
    end
end


%Get TDOA (bit overkill but i made it for other amount of mics as well)
function dt = est_TDOA(sigs, mics, c, fs, d)
    % gets TDOA's (dt_21, dt_31 ...) 
    max_lag = ceil((d / c) *fs); %The max time a sound could take from M1 to one of the other mics (We need this later for xcorr)
    
    n = size(mics, 1);
    dt = zeros(n -1, 1); % make it a column so it lines up later to become part of matrix A
    for m = 2:n
        [R, lags] = xcorr(sigs(:,m), sigs(:,1), max_lag);
        [~, idx] = max(R);
        dt(m-1) = lags(idx)/fs;
    end
end


%Solve Ax =b
function p_est = localise_sound_source(dt, mics, c)
    %solves Ax=b (or Qu=b) for 5 mics
    A = [mics(2:end, :) - mics(1, :), c* dt];
    b = 0.5 * (sum(mics(2:end, :).^2, 2) - sum(mics(1, :).^2) - (c * dt).^2);
    if rcond(A) < 1e-12 % For small a values and far away sources it gave a warning this fixes it (Warning: Matrix is close to singular or badly scaled. Results may be inaccurate. RCOND =  2.555762e-17.)
        p_est = [NaN, NaN, NaN];
        return;
    end

    b = A \ b;
    p_est = b(1:3)';
end