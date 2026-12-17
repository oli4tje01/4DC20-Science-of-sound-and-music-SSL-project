% Parameters
d = 0.20;             % distance from M1 to each outer microphone (m)
c = 343;              % speed of sound (m/s)
p = [0.5; 0.8; 1.0];  % source position (m)

if ~isfinite(d) || ~isfinite(c) || d <= 0 || c <= 0
    error('Spacing and sound speed must be positive.')
end

% Microphone coordinates (m)
a = d / sqrt(3);
M = a * [ 0  0  0
          1  1  1
          1 -1 -1
         -1  1 -1
         -1 -1  1];

%Distances and arrival time differences
r = zeros(5,1);
for i = 1:5
    m_i = M(i,:)';             % position of microphone i
    r(i) = norm(p - m_i);
end
tau = (r(2:5) - r(1)) / c;    % t_i - t_1 for M2 to M5 (s)

% Source localisation (Eq. 7)
delta = c * tau;               % path differences (m)
roundoff = 64*eps(d);          % allow for rounding at the baseline length
if max(abs(delta)) > d + roundoff
    error('A path difference exceeds the microphone spacing.')
end

Q = [M(2:5,:), delta];
b = (d^2 - delta.^2) / 2;

rcondQ = rcond(Q);
if sum(delta) <= 0 || rcondQ == 0
    error('No unique physical solution.')
end

u = Q \ b;                    

% Results
p_hat = u(1:3)                 
e = norm(p_hat - p)            
condQ = cond(Q)                

validation
