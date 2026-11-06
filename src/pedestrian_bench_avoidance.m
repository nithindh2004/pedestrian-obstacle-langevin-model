function pedestrian_bench_avoidance()

v0    = 1.3;
sigma = 0.9;
alpha = 2.0;
beta  = 1.9;
nu    = 1.0;
dt    = 0.02;
nReal = 20;

origin      = [1, 1];
destination = [18, 9];

bench.center   = [9.5, 5];
bench.halfsize = [1.2, 0.4];
lambda = 1.0;
krep   = 3.0;
biasStrength = 1.5;   % lateral push toward assigned side
biasRange    = 2.5;   % range over which the side bias acts

[xsA, usA, TA, NA] = build_slow_path(origin, destination, bench, v0, lambda, krep, dt, +1, biasStrength, biasRange);
[xsB, usB, TB, NB] = build_slow_path(origin, destination, bench, v0, lambda, krep, dt, -1, biasStrength, biasRange);

figure; hold on; axis equal
rectangle('Position', [bench.center - bench.halfsize, 2*bench.halfsize], ...
    'FaceColor', [0.85 0.6 0.5], 'EdgeColor', 'k');
plot(xsA(:,1), xsA(:,2), 'k--', 'LineWidth', 2);
plot(xsB(:,1), xsB(:,2), 'k--', 'LineWidth', 2, 'HandleVisibility', 'off');

for r = 1:nReal
    if mod(r,2) == 0
        traj = simulate_fast(xsA, usA, TA, NA, origin, v0, sigma, alpha, beta, nu, dt);
        col = [0.2 0.4 0.8 0.35];
    else
        traj = simulate_fast(xsB, usB, TB, NB, origin, v0, sigma, alpha, beta, nu, dt);
        col = [0.8 0.4 0.2 0.35];
    end
    plot(traj(:,1), traj(:,2), 'Color', col, 'HandleVisibility', 'off');
end

plot(origin(1), origin(2), 'go', 'MarkerFaceColor', 'g', 'MarkerSize', 8);
plot(destination(1), destination(2), 'ro', 'MarkerFaceColor', 'r', 'MarkerSize', 8);
xlabel('x [m]'); ylabel('y [m]');
title('Simulated pedestrian trajectories around a bench (two route choices)');
legend( 'planned paths','origin','destination', 'location', 'southeast');
end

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