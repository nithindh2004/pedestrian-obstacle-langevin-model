function pedestrian_bench_figures()

v0 = 1.3;
dt = 0.02;

origin      = [1, 1];
destination = [18, 9];

bench.center   = [9.5, 5];
bench.halfsize = [1.2, 0.4];
lambda = 1.0;
krep   = 3.0;
biasStrength = 1.5;
biasRange    = 2.5;

[xsA, usA, TA, NA] = build_slow_path(origin, destination, bench, v0, lambda, krep, dt, +1, biasStrength, biasRange);
[xsB, usB, TB, NB] = build_slow_path(origin, destination, bench, v0, lambda, krep, dt, -1, biasStrength, biasRange);

%  FIGURE 1: schematic geometry 
figure; hold on; axis equal
rectangle('Position', [bench.center - bench.halfsize, 2*bench.halfsize], ...
    'FaceColor', [0.85 0.6 0.5], 'EdgeColor', 'k');

plot([origin(1) destination(1)], [origin(2) destination(2)], 'k:', 'LineWidth', 1.2);
plot(xsA(:,1), xsA(:,2), 'Color', [0.2 0.4 0.8], 'LineWidth', 1.5);
plot(xsB(:,1), xsB(:,2), 'Color', [0.8 0.4 0.2], 'LineWidth', 1.5);

% annotating forces at a representative point on route A, just before the bench
kAnn = find(xsA(:,1) > 6.5, 1);
p  = xsA(kAnn,:);
att = destination - p; att = att/norm(att);
[rhat, d] = bench_repulsion(p, bench);
rep = krep*exp(-d/lambda)*rhat;
scl = 0.8;
quiver(p(1), p(2), scl*att(1), scl*att(2), 0, 'Color', [0 0.5 0], 'LineWidth', 1.5, 'MaxHeadSize', 1);
quiver(p(1), p(2), scl*rep(1), scl*rep(2), 0, 'Color', [0.6 0 0], 'LineWidth', 1.5, 'MaxHeadSize', 1);
text(p(1)+scl*att(1)+0.2, p(2)+scl*att(2), 'F_{att}', 'Color', [0 0.5 0], 'FontWeight', 'bold');
text(p(1)+scl*rep(1)+0.2, p(2)+scl*rep(2)-0.3, 'F_{rep}', 'Color', [0.6 0 0], 'FontWeight', 'bold');

% annotating local frame (tangent/normal) at same point on route A
kFr = find(xsA(:,1) > 12, 1);
pf = xsA(kFr,:);
quiver(pf(1), pf(2), scl*TA(kFr,1), scl*TA(kFr,2), 0, 'Color', 'k', 'LineWidth', 1.5, 'MaxHeadSize', 1);
quiver(pf(1), pf(2), scl*NA(kFr,1), scl*NA(kFr,2), 0, 'Color', 'k', 'LineWidth', 1.5, 'MaxHeadSize', 1);
text(pf(1)+scl*TA(kFr,1)+0.2, pf(2)+scl*TA(kFr,2), 'T', 'FontWeight', 'bold');
text(pf(1)+scl*NA(kFr,1)+0.2, pf(2)+scl*NA(kFr,2), 'N', 'FontWeight', 'bold');

plot(origin(1), origin(2), 'go', 'MarkerFaceColor', 'g', 'MarkerSize', 8);
plot(destination(1), destination(2), 'ro', 'MarkerFaceColor', 'r', 'MarkerSize', 8);
text(origin(1)-0.3, origin(2)-0.6, 'Origin');
text(destination(1)-1.8, destination(2)+0.6, 'Destination');
text(bench.center(1), bench.center(2), 'Bench', 'HorizontalAlignment', 'center');

xlabel('x [m]'); ylabel('y [m]');
title('Figure 1: Platform geometry and planning-rule force decomposition');
xlim([0 20]); ylim([-1 11]);

% FIGURE 2: tactical trajectories alone 
figure; hold on; axis equal
hBench = rectangle('Position', [bench.center - bench.halfsize, 2*bench.halfsize], ...
    'FaceColor', [0.85 0.6 0.5], 'EdgeColor', 'k');
hA = plot(xsA(:,1), xsA(:,2), 'Color', [0.2 0.4 0.8], 'LineWidth', 2.2);
hB = plot(xsB(:,1), xsB(:,2), 'Color', [0.8 0.4 0.2], 'LineWidth', 2.2);
hO = plot(origin(1), origin(2), 'go', 'MarkerFaceColor', 'g', 'MarkerSize', 8);
hD = plot(destination(1), destination(2), 'ro', 'MarkerFaceColor', 'r', 'MarkerSize', 8);
xlabel('x [m]'); ylabel('y [m]');
title('Figure 2: Tactical trajectories x_s^{(+)}(t) and x_s^{(-)}(t)');
legend([hBench, hA, hB, hO, hD], ...
    {'bench', 'route A (x_s^{(+)})', 'route B (x_s^{(-)})', 'origin', 'destination'}, ...
    'Location', 'southeast');
xlim([0 20]); ylim([-1 11]);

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
