% Check matrix solution
if any(~isfinite(u))
    error('The matrix solve failed')
end

detQ = 4*a^3 * sum(delta);       % Eq. 11 
if rcondQ < 1e-6
    warning('Small delay errors can cause large position errors')
end

% Calculate each coordinate directly (Eqs. 15-21)
% Adding the four equations cancels x, y and z
r1 = sum(b) / sum(delta);
q = b - delta * r1;              % q(1) to q(4) correspond to M2 to M5

x = ( q(1) + q(2) - q(3) - q(4)) / (4*a);
y = ( q(1) - q(2) + q(3) - q(4)) / (4*a);
z = ( q(1) - q(2) - q(3) + q(4)) / (4*a);
p_explicit = [x; y; z];

scale = max(d, norm(p_hat));
tolerance = 1e-8 * scale;        % allowed difference
u_explicit = [p_explicit; r1];
if norm(u - u_explicit) > tolerance
    warning('The matrix and explicit solutions disagree')
end

% Check if estimated distances make sense
r_fit = zeros(5,1);
r_fit(1) = u(4);
r_fit(2:5) = u(4) + delta;
if min(r_fit) < -64*eps(scale)
    warning('A fitted distance is negative beyond round-off.')
end

% Check if estimated positions create the same original delays
r_hat = zeros(5,1);
for i = 1:5
    m_i = M(i,:)';
    r_hat(i) = norm(p_hat - m_i);
end
tau_hat = (r_hat(2:5) - r_hat(1)) / c;

range_residual = abs(u(4) - r_hat(1));      % m
tdoa_residual = max(abs(tau_hat - tau));    % s
if range_residual > tolerance || c*tdoa_residual > tolerance
    warning('The estimated position is inconsistent with the delays')
end

% Relative position error
if norm(p) > 0
    relative_error_percent = 100 * e / norm(p);
else
    relative_error_percent = NaN;           % undefined at M1
end
