% Simulation parameters
c = 343;                           % Speed of sound (m/s)
spacings = logspace(-2,0,7);        % Microphone spacings (m)
distances = [0.5 1 1.5 2 3 4 5 6 8 10]; % Source distances (m)
sigma_us = [0.1 1 10];             % Timing error standard deviation (us)
nDirections = 16;                  % Number of source directions
nNoise = 30;                       % Noise realisations per direction
seed = 42;                         % For reproducible results
rng(seed,'twister')

% Plot the nearest simulated values 
[~,fixedR] = min(abs(distances - 5));
[~,fixedD] = min(abs(spacings - 0.1));
[~,fixedSigma] = min(abs(sigma_us - 1));

% Distribute source directions evenly around a sphere
directions = zeros(3,nDirections);
for j = 1:nDirections
    z = 1 - 2*(j - 0.5)/nDirections;
    phi = (j - 1)*pi*(3 - sqrt(5));
    radius = sqrt(1 - z^2);
    directions(:,j) = [radius*cos(phi); radius*sin(phi); z];
end

% Each combination of d, R and sigma has the same number of trials
nD = length(spacings);
nR = length(distances);
nS = length(sigma_us);
nTrials = nDirections*nNoise;
condQ = zeros(nDirections,nD,nR);
errors = nan(nTrials,nD,nR,nS);    
rangeResidual = nan(size(errors)); 
singular = false(size(errors));
solveFailed = false(size(errors));
impossible = false(size(errors));
negativeRange = false(size(errors));
poorCondition = false(size(errors));

% Exact geometry and arrival time differences
for id = 1:nD
    d = spacings(id);
    a = d / sqrt(3);
    M = a * [ 0  0  0
              1  1  1
              1 -1 -1
             -1  1 -1
             -1 -1  1];
    edge = sqrt(8/3)*d;
    roundoff = 64*eps(d);

    for ir = 1:nR
        R = distances(ir);
        for j = 1:nDirections
            p = R * directions(:,j);
            r = zeros(5,1);
            for i = 1:5
                m_i = M(i,:)';
                r(i) = norm(p - m_i);
            end
            tau = (r(2:5) - r(1)) / c;
            Q_exact = [M(2:5,:), c*tau];
            condQ(j,id,ir) = cond(Q_exact);   % 2-norm, before adding noise

            % Independent arrival errors, with M1 shared by all four delays
            for is = 1:nS
                sigma = sigma_us(is)*1e-6;    % seconds
                for n = 1:nNoise
                    k = (j-1)*nNoise + n;
                    dt = sigma*randn(5,1);
                    tau_noisy = tau + dt(2:5) - dt(1);
                    delta = c*tau_noisy;

                    % Path differences need to be limited
                    outsideM1 = max(abs(delta)) > d + roundoff;
                    outsideOuter = max(delta) - min(delta) > edge + roundoff;
                    impossible(k,id,ir,is) = outsideM1 || outsideOuter || sum(delta) <= 0;

                    % Localisation using Eq. 7
                    Q = [M(2:5,:), delta];
                    b = (d^2 - delta.^2) / 2;
                    rcondQ = rcond(Q);
                    % A negative sum is not physically possible, but Q may still be invertible.
                    if sum(delta) == 0 || rcondQ == 0
                        singular(k,id,ir,is) = true;
                        continue
                    end
                    poorCondition(k,id,ir,is) = rcondQ < 1e-6;
                    u = Q \ b;
                    if any(~isfinite(u))
                        solveFailed(k,id,ir,is) = true;
                        continue
                    end

                    % Keep every finite estimate
                    p_hat = u(1:3);
                    errors(k,id,ir,is) = norm(p_hat - p);
                    rangeResidual(k,id,ir,is) = abs(u(4) - norm(p_hat));
                    r_fit = u(4) + [0; delta];
                    tolerance = 64*eps(max(d,norm(p_hat)));
                    negativeRange(k,id,ir,is) = min(r_fit) < -tolerance;
                end
            end
        end
    end
end

% Statistics over directions and noise realisations for each (d, R, sigma)
physicalFailure = impossible | negativeRange;
failure = singular | solveFailed | physicalFailure;
failureRate = reshape(100*mean(failure,1),nD,nR,nS);
medianError = nan(nD,nR,nS);
rmsError = nan(nD,nR,nS);
p95Error = nan(nD,nR,nS);
for id = 1:nD
    for ir = 1:nR
        for is = 1:nS
            e = errors(:,id,ir,is);
            e = sort(e(isfinite(e)));
            if ~isempty(e)
                medianError(id,ir,is) = median(e);
                rmsError(id,ir,is) = sqrt(mean(e.^2));
                rank95 = ceil(0.95*length(e));   % nearest-rank percentile
                p95Error(id,ir,is) = e(rank95);
            end
        end
    end
end
relativeMedianPercent = 100*medianError ./ distances;
medianCondQ = reshape(median(condQ,1),nD,nR);

% Save numerical results and settings
if ~isfolder('extra/results')
    mkdir('extra/results')
end
if ~isfolder('extra/figures')
    mkdir('extra/figures')
end
save('extra/results/sensitivity_compact.mat','c','spacings','distances','sigma_us', ...
    'seed','nDirections','nNoise','directions','errors','rangeResidual', ...
    'singular','solveFailed','impossible','negativeRange','poorCondition', ...
    'failureRate','medianError','rmsError','p95Error','relativeMedianPercent', ...
    'condQ','medianCondQ','fixedD','fixedR','fixedSigma')

fprintf('Singular systems %d, failed solves %d, physical failures %d, poor conditioning %d\n', ...
    nnz(singular),nnz(solveFailed),nnz(physicalFailure),nnz(poorCondition))
for is = 1:nS
    rates = failureRate(:,:,is);
    fprintf('Sigma = %g us, mean failure rate %.2f %%, maximum %.2f %%\n', ...
        sigma_us(is),mean(rates(:)),max(rates(:)))
end
fprintf('\nAt d = %g m and R = %g m, including all finite estimates\n', ...
    spacings(fixedD),distances(fixedR))
fprintf('Sigma (us)   Median (m)    RMS (m)    P95 (m)   Failure (%%)\n')
for is = 1:nS
    fprintf('%9g %12.4g %10.4g %10.4g %12.2f\n',sigma_us(is), ...
        medianError(fixedD,fixedR,is),rmsError(fixedD,fixedR,is), ...
        p95Error(fixedD,fixedR,is),failureRate(fixedD,fixedR,is))
end

% Median localisation error versus spacing and distance
labels = compose('%g \\mus',sigma_us);
figure
loglog(spacings,reshape(medianError(:,fixedR,:),nD,nS),'-o','LineWidth',1.5)
grid on
xlabel('Microphone spacing d (m)')
ylabel('Median position error (m)')
title(sprintf('Source distance R = %g m',distances(fixedR)))
legend(labels,'Location','southwest')
savePlot('spacing')

figure
loglog(distances,reshape(medianError(fixedD,:,:),nR,nS),'-o','LineWidth',1.5)
grid on
xlabel('Source distance R (m)')
ylabel('Median position error (m)')
title(sprintf('Microphone spacing d = %g m',spacings(fixedD)))
legend(labels,'Location','northwest')
savePlot('distance')

% Conditioning of the exact equations
ratio = distances ./ spacings';
figure
loglog(ratio(:),medianCondQ(:),'.','MarkerSize',12)
grid on
xlabel('Source distance / microphone spacing, R/d')
ylabel('Median cond(Q) over directions (2-norm)')
title('Conditioning with exact delays')
savePlot('conditioning')

function savePlot(name)
if isprop(gcf,'Theme')
    theme(gcf,'light')
end
set(gca,'FontSize',12)
ax = gca;
ax.Toolbar.Visible = 'off';
drawnow
exportgraphics(gcf,['extra/figures/sensitivity_compact_' name '.png'],'Resolution',200)
end
