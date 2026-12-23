%% 6-DOF vibration isolation: state-space A matrix
% Rigid box on 4 identical vertical isolators, one under each bottom corner.
% Needs the Symbolic Math Toolbox (and Control System Toolbox for ss()).
%
% Units : inches, lbf, seconds. Angles in radians.
% Axes  : origin at the CG (center of the box), x along W, y along L, z up.
% States: [x y z thx thy thz xdot ydot zdot thxdot thydot thzdot]'
%         (all relative to the base)
% Input : base acceleration [xg'' yg'' zg'' thxg'' thyg'' thzg'']'

clear; clc;

%% Symbolic variables
syms W L H m k_a k_l c_a c_l positive
% W, L, H : box width (x), length (y), height (z)            [in]
% m       : mass = weight / 386.089                          [lbf*s^2/in]
% k_a,c_a : isolator vertical stiffness / damping            [lbf/in], [lbf*s/in]
% k_l,c_l : isolator horizontal stiffness / damping          [lbf/in], [lbf*s/in]

%% Mass matrix (uniform solid box, inertias about the CG)
Jx = m*(L^2 + H^2)/12;
Jy = m*(W^2 + H^2)/12;
Jz = m*(W^2 + L^2)/12;
M  = diag([m, m, m, Jx, Jy, Jz]);

%% Stiffness and damping matrices, summed over the 4 corner isolators
corners = [ W/2,  L/2, -H/2;      % isolator positions relative to the CG
            W/2, -L/2, -H/2;
           -W/2,  L/2, -H/2;
           -W/2, -L/2, -H/2];

Kiso = diag([k_l, k_l, k_a]);     % one isolator's stiffness in x, y, z
Ciso = diag([c_l, c_l, c_a]);     % one isolator's damping in x, y, z

K = sym(zeros(6));
C = sym(zeros(6));
for i = 1:4
    r  = corners(i,:);
    rx = [   0    -r(3)   r(2);   % skew matrix: rx*v = cross(r, v)
           r(3)     0    -r(1);
          -r(2)   r(1)     0  ];
    T  = [eye(3), -rx];           % CG motion [d; theta] -> isolator deflection (d + theta x r)
    K  = K + T.' * Kiso * T;      % T' maps the isolator force back to force + moment at the CG
    C  = C + T.' * Ciso * T;
end
K = simplify(K)
C = simplify(C)

%% State matrix A = [0 I; -M^-1 K, -M^-1 C]
A = [sym(zeros(6)), sym(eye(6));
     -(M\K),         -(M\C)];
A = simplify(A)


%% A for this box: W = 8 in, L = 5 in, H = 5.5 in, weight 4.5 lb (k, c still symbolic)
W_val = 7;  L_val = 4.5;  H_val = 3.5;
m_val = 5/386.4;                       % lbf*s^2/in
A_box = subs(A, [W, L, H, m], [W_val, L_val, H_val, m_val]);
disp(vpa(A_box, 6))

%% Fully numeric model: replace these with your isolator datasheet values
k_a_val = 26;    % lbf/in    (placeholder)
k_l_val = 26*3; %is 10.7/4    % lbf/in    (placeholder)
c_a_val = 0.1;   % lbf*s/in  (placeholder)
c_l_val = 0.1;   % lbf*s/in  (placeholder)

A_num = double(subs(A_box, [k_a, k_l, c_a, c_l], [k_a_val, k_l_val, c_a_val, c_l_val]));
B  = [zeros(6); -eye(6)];
Cy = [A_num(7:12, :);          % outputs 1-6: absolute payload acceleration
      eye(6), zeros(6)];       % outputs 7-12: displacement relative to the base
D  = zeros(12, 6);

%% Poles: natural frequency and damping ratio of each mode
p    = eig(A_num);
p    = p(imag(p) >= 0);        % one of each conjugate pair
fn   = abs(p) / (2*pi)        % Hz
zeta = -real(p) ./ abs(p);


%% State-space object (Control System Toolbox)
if exist('ss', 'file')
    sys = ss(A_num, B, Cy, D);
end

