function tab = csrk_tableau()
%CSRK_TABLEAU Exact 5-stage 2nd-order convex-splitting RK tableau (Zaitzeff-Esedoglu-Garikipati).
% Values match references/energy_time_20261116/exact_coefficients.json to full IEEE double precision.
%
% Copyright (c) 2026 Minghui Li, Zixian Liu, and Shipeng Xu
% School of Mathematical Sciences, Jiangxi Science and Technology Normal University,
% Nanchang 330038, China. Contact: minghuili_xmu@163.com
% License: MIT (see LICENSE in repository root).
% Citation: If you use this code or method in your work, please cite:
%   M. Li, Z. Liu, and S. Xu, "A Second-Order Original-Energy-Dissipative Convex
%   Splitting and Balanced-Tree hp Spectral-Element Method for Thermodynamically
%   Consistent Anisotropic Dendritic Solidification" (2026).
%   https://github.com/minghuili123456789/anisotropic-dendrite-csrk-hp

gamma = zeros(5, 5);
gamma(1, 1) = 4976803936043483 / 562949953421312;
gamma(2, 1) = -2082589423061501 / 2251799813685248;
gamma(2, 2) = 377201826898289 / 70368744177664;
gamma(3, 1) = -625276555407243 / 140737488355328;
gamma(3, 2) = 6801669300241057 / 1125899906842624;
gamma(3, 3) = 1069322022076663 / 1125899906842624;
gamma(4, 1) = -3701822420982567 / 1125899906842624;
gamma(4, 2) = 6636883661388099 / 1125899906842624;
gamma(4, 3) = -789592142461061 / 2251799813685248;
gamma(4, 4) = 1552965388748447 / 9007199254740992;
gamma(5, 1) = -5.5393810302077539901023e142 / 1.4222735077560436221556e142;
gamma(5, 2) = -1.9075197633433835366451e142 / 5.6890940310241744886223e142;
gamma(5, 3) =  2.8272635907819358990803e142 / 5.6960038318078638774042e141;
gamma(5, 4) = -3878534430496205 / 2251799813685248;
gamma(5, 5) =  8651096289704393 / 1125899906842624;

theta = zeros(5, 5);
theta(1, 1) = 1.0;
theta(2, 1) = 5012702193942813 / 576460752303423488;
theta(2, 2) = 571448050109480675 / 576460752303423488;
theta(3, 1) = 5012702193942813 / 576460752303423488;
theta(3, 2) = 4464094367481281 / 4503599627370496;
theta(3, 3) = 43971071876707 / 576460752303423488;
theta(4, 4) = 1.0;
theta(5, 4) = 4502329576714159 / 4503599627370496;
theta(5, 5) = 1270050656337 / 4503599627370496;

% Verify order conditions (a5, b5, c5) = (1, 1/2, 1/2)
S = sum(gamma, 2);
a = zeros(6, 1); b = zeros(6, 1); c = zeros(6, 1);
for m = 1:5
    a(m+1) = (1 + gamma(m, 1:m) * a(1:m)) / S(m);
    b(m+1) = (a(m+1) + gamma(m, 1:m) * b(1:m)) / S(m);
    c(m+1) = (theta(m, 1:m) * a(1:m) + gamma(m, 1:m) * c(1:m)) / S(m);
end
assert(abs(a(6) - 1.0) < 1e-14 && abs(b(6) - 0.5) < 1e-14 && abs(c(6) - 0.5) < 1e-14, ...
    'CSRK tableau failed 2nd-order conditions');

% Verify backward Cholesky-like energy-dissipation weights s_jj > 0
g = zeros(5, 5);
s_diag = zeros(5, 1);
for m = 5:-1:1
    for i = 1:m
        acc = 0.0;
        for j = m+1:5
            s_jm = sum(g(j, 1:m));
            acc = acc + g(j, i) * s_jm / s_diag(j);
        end
        g(m, i) = gamma(m, i) - acc;
    end
    s_diag(m) = sum(g(m, 1:m));
end
assert(all(s_diag > 0), 'CSRK tableau failed positive dissipation condition s_jj > 0');

tab = struct('gamma', gamma, 'theta', theta, 'S', S, 'abscissae', a, 's_diag', s_diag);
end
