function validate_model()
% VALIDATE_MODEL  Quantitative sanity checks for the bench-avoidance Langevin model.
%   1. Geometry of the two planned (tactical) paths: length, maximum deviation from
%      the straight origin-destination line, and minimum clearance to the bench.
%   2. Fluctuation statistics of a large stochastic ensemble: the transverse
%      deviation eta should be approximately Gaussian with
%      std = sigma / sqrt(8*nu*beta), the stationary value of the damped
%      oscillator  d(eta) = u_perp dt,  d(u_perp) = (-2 nu u_perp - 2 beta eta) dt + sigma dW
%      (straight-path approximation).
%   3. Obstacle safety: minimum distance of any simulated trajectory to the bench.
% Uses the same parameters as pedestrian_bench_avoidance.m.  Runs in MATLAB or GNU Octave.

rng_seed = 1;
if exist('rng', 'file'), rng(rng_seed); else, randn('seed', rng_seed); end %#ok<RAND>

v0 = 1.3; sigma = 0.9; alpha = 2.0; beta = 1.9; nu = 1.0; dt = 0.02;
origin = [1, 1]; destination = [18, 9];
bench.center = [9.5, 5]; bench.halfsize = [1.2, 0.4];
lambda = 1.0; krep = 3.0; biasStrength = 1.5; biasRange = 2.5;
nReal = 2000;

direct = norm(destination - origin);
lineDir = (destination - origin) / direct;
lineNrm = [-lineDir(2), lineDir(1)];

fprintf('Direct origin-destination distance: %.2f m\n\n', direct);
sides = [+1, -1];
names = {'route A (s=+1)', 'route B (s=-1)'};
for i = 1:2
    [xs, us, T, N] = build_slow_path(origin, destination, bench, v0, lambda, krep, dt, ...
                                     sides(i), biasStrength, biasRange);
    L = sum(sqrt(sum(diff(xs).^2, 2)));
    dev = max(abs((xs - origin) * lineNrm'));
    clr = inf;
    for k = 1:size(xs, 1)
        [~, d] = bench_repulsion(xs(k,:), bench); clr = min(clr, d);
    end
    fprintf('%s: length %.2f m (%.2fx direct), max deviation from direct line %.2f m, min clearance %.2f m\n', ...
            names{i}, L, L/direct, dev, clr);

    etaAll = []; minClr = inf; nTouch = 0;
    for r = 1:nReal
        tr = simulate_fast(xs, us, T, N, origin, v0, sigma, alpha, beta, nu, dt);
        eta = sum((tr - xs) .* N, 2);
        n = size(tr, 1);
        etaAll = [etaAll; eta(round(n/4):round(3*n/4))]; %#ok<AGROW>
        runClr = inf;
        for k = 1:n
            [~, d] = bench_repulsion(tr(k,:), bench); runClr = min(runClr, d);
        end
        minClr = min(minClr, runClr);
        nTouch = nTouch + (runClr == 0);
    end
    fprintf('   %d realisations: std(eta) = %.3f m (theory %.3f m), closest approach to bench %.2f m, runs touching bench %d\n\n', ...
            nReal, std(etaAll), sigma/sqrt(8*nu*beta), minClr, nTouch);
end
end

% ---- helper functions (identical to pedestrian_bench_avoidance.m) ----
function traj = simulate_fast(xs, us, T, N, origin, v0, sigma, alpha, beta, nu, dt)
n = size(xs,1);
traj = zeros(n,2);
traj(1,:) = origin;
uPar = v0; uPerp = 0;
for k = 1:n-1
    eta = dot(traj(k,:) - xs(k,:), N(k,:));
    usK = norm(us(k,:));
    duPar  = -2*alpha*(uPar - usK)*dt + sigma*sqrt(dt)*randn;
    duPerp = (-2*nu*uPerp - 2*beta*eta)*dt + sigma*sqrt(dt)*randn;
    uPar  = uPar + duPar;
    uPerp = uPerp + duPerp;
    u = uPar*T(k,:) + uPerp*N(k,:);
    traj(k+1,:) = traj(k,:) + u*dt;
end
end

function [xs, us, T, N] = build_slow_path(origin, destination, bench, v0, lambda, krep, dt, side, biasStrength, biasRange)
maxSteps = 5000;
xs = zeros(maxSteps, 2);
xs(1,:) = origin;
k = 1;
while norm(xs(k,:) - destination) > 0.15 && k < maxSteps
    [rhat, d] = bench_repulsion(xs(k,:), bench);
    att = destination - xs(k,:);
    att = att / norm(att);
    rep = krep * exp(-d/lambda) * rhat;
    dc = norm(xs(k,:) - bench.center);
    perp = [-att(2), att(1)];
    bias = side * biasStrength * exp(-dc/biasRange) * perp;
    dir = att + rep + bias;
    dir = dir / norm(dir);
    xs(k+1,:) = xs(k,:) + v0*dir*dt;
    k = k + 1;
end
xs = xs(1:k,:);
us = zeros(size(xs));
us(2:end-1,:) = (xs(3:end,:) - xs(1:end-2,:)) / (2*dt);
us(1,:)   = (xs(2,:) - xs(1,:)) / dt;
us(end,:) = (xs(end,:) - xs(end-1,:)) / dt;
speed = sqrt(sum(us.^2, 2));
speed(speed < 1e-6) = 1e-6;
T = us ./ speed;
N = [-T(:,2), T(:,1)];
end

function [rhat, d] = bench_repulsion(p, bench)
lo = bench.center - bench.halfsize;
hi = bench.center + bench.halfsize;
closest = min(max(p, lo), hi);
vec = p - closest;
d = norm(vec);
if d > 1e-9
    rhat = vec / d;
else
    rhat = p - bench.center;
    rhat = rhat / (norm(rhat) + 1e-9);
end
end
