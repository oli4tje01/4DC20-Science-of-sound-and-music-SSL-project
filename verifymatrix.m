clear; clc; close all;
c  = 343;      % Air speed [m/s]
fs = 100e3;    % Sampling frequency [Hz]; > 2 x 20 kHz (Nyquist), 100 kHz is plenty

%% STEP 1 - verify the ideal model (reproduces Table 3 / Section 8 of the formulation)
d = 0.20;  M = get_mics(d);                  % d = reference baseline [m], h = d/sqrt(3)
p = [0.5; 0.8; 1.0];
[delta, r] = exact_delta(M, p);
fprintf('r_i [m]      : '); fprintf('%.6f ', r); fprintf('\n');
fprintf('dt_i1 [us]   : '); fprintf('%.3f ', 1e6*delta/c); fprintf('\n');

A = [M(2:5,:), delta];                       % M1 = origin
fprintf('det(A)       = %.6e m^4   (formulation: 2.293573e-04)\n', det(A));
fprintf('4 h^3 sum(delta) = %.6e   (Eq. 13)\n', 4*(d/sqrt(3))^3*sum(delta));

[p1, r1]  = solve_tdoa(M, delta);
[p2, r1c] = solve_tetra_closed(d, delta);
fprintf('error A\\b          = %.2e m\n', norm(p1-p));
fprintf('error closed form = %.2e m\n', norm(p2-p));
fprintf('r1 estimate = %.6f m (true %.6f)\n', r1, r(1));

%% True sources for initial testing: x, y, z [m], freq [Hz]
sources = [
    0.30,  0.35, -0.20,   400;
    0.80, -0.50,  0.40,   400;
    1.80,  1.20,  1.15,   400;
    1.00,  0.60,  0.40,  1500;
];
a = 1;  d = sqrt(3)*a;  M = get_mics(d);     % your old get_mics2(a) used a = h  ->  d = sqrt(3)*a
for s = 1:size(sources,1)
    ps = sources(s,1:3).';
    dl = exact_delta(M, ps);
    [pe,~,kap] = solve_tdoa(M, dl);
    fprintf('source %d (%4d Hz): exact-TDOA error %.1e m, cond_inf(A) = %.1f\n', s, sources(s,4), norm(pe-ps), kap);
end

%% Local functions
function M = get_mics(d)
% Centred regular tetrahedron, reference baseline d [m]; M1 at the centroid.
    h = d/sqrt(3);
    M = [ 0,  0,  0;     % M1 (reference)
          h,  h,  h;     % M2
          h, -h, -h;     % M3
         -h,  h, -h;     % M4
         -h, -h,  h];    % M5
end

function [delta, r] = exact_delta(M, p)
% Exact distance differences delta_i = r_i - r_1 (i = 2..5); p is 3 x n.
    n = size(p,2);  r = zeros(5,n);
    for i = 1:5
        r(i,:) = sqrt(sum((p - repmat(M(i,:).',1,n)).^2, 1));
    end
    delta = r(2:5,:) - repmat(r(1,:),4,1);
end

function [p, r1, kappa] = solve_tdoa(M, delta)
% Solve A*u = b (formulation Eq. 9-10); delta is 4 x n.
    n = size(delta,2);  p = zeros(3,n);  r1 = zeros(1,n);  kappa = zeros(1,n);
    m1 = M(1,:);  Dm = M(2:5,:) - repmat(m1,4,1);
    q  = sum(M(2:5,:).^2,2) - sum(m1.^2);
    for j = 1:n
        A = [Dm, delta(:,j)];
        b = 0.5*(q - delta(:,j).^2);
        u = A\b;
        p(:,j) = u(1:3);  r1(j) = u(4);  kappa(j) = cond(A,inf);
    end
end

function [p, r1] = solve_tetra_closed(d, delta)
% Closed form for the centred tetrahedron (formulation Eq. 17-19).
    h  = d/sqrt(3);
    S  = sum(delta,1);
    b  = 0.5*(d^2 - delta.^2);
    r1 = sum(b,1) ./ S;
    q  = b - delta .* repmat(r1,4,1);
    x = (q(1,:) + q(2,:) - q(3,:) - q(4,:))/(4*h);
    y = (q(1,:) - q(2,:) + q(3,:) - q(4,:))/(4*h);
    z = (q(1,:) - q(2,:) - q(3,:) + q(4,:))/(4*h);
    p = [x; y; z];
end