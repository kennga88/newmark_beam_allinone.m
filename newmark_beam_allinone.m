% newmark_beam_allinone.m
% Single-file: FEM assembly, eigenanalysis, Rayleigh damping, time-step selection,
% Newmark average-acceleration integration, static validation, plots & animation.
% Euler-Bernoulli beam (2-node elements), pinned-pinned support.
% -------------------------------------------------------------------------
clear; close all; clc;
fprintf('newmark_beam_allinone: FEM + eigen + Rayleigh + Newmark integration\n\n');

%% ---------------- PARAMETERS (geometry & material) ----------------
L   = 5.0;            % total length (m)
E   = 200e9;          % Young's modulus (Pa)
I   = 1e-4;           % area moment (m^4)
A   = 1e-2;           % cross-sectional area (m^2)
rho = 7800;           % density (kg/m^3)

nElem = 20;           % number of elements (changeable)
nNode = nElem + 1;
Le = L / nElem;
ndof = 2 * nNode;     % dofs: [v1,theta1, v2,theta2, ..., vN,thetaN]

% ---------- Dynamic load & simulation controls (edit as needed) ----------
P0 = 1000;            % peak dynamic load (N) applied at midspan vertical DOF
t_pulse = 0.1;        % triangular pulse duration (s): P0 -> 0
P_static = 0;         % optional static concentrated load (N)
t_end = 3.0;          % total simulation time (s)
mode_of_interest = 2; % which mode to base time step on (1,2,3,...)
points_per_period = 20; % points per period (20..40 recommended)
animateFlag = true;   % true = create simple animation at end
saveVideo = false;    % set true to write a .mp4 (requires VideoWriter)

%% ---------------- ASSEMBLE GLOBAL K and M ----------------
K = zeros(ndof, ndof);
M = zeros(ndof, ndof);

for e = 1:nElem
    % Element stiffness and consistent mass (standard Euler-Bernoulli 2-node)
    k_e = (E*I) / (Le^3) * [12,    6*Le,   -12,    6*Le;
                           6*Le, 4*Le^2, -6*Le,  2*Le^2;
                           -12,  -6*Le,  12,    -6*Le;
                           6*Le, 2*Le^2, -6*Le,  4*Le^2];
    m_e = (rho*A*Le)/420 * [156,    22*Le,  54,    -13*Le;
                            22*Le, 4*Le^2, 13*Le, -3*Le^2;
                            54,     13*Le, 156,    -22*Le;
                            -13*Le,-3*Le^2,-22*Le, 4*Le^2];
    % global indices for element connecting node e and e+1 (MATLAB 1-based)
    n1 = e; n2 = e+1;
    ID = [2*(n1-1)+1, 2*(n1-1)+2, 2*(n2-1)+1, 2*(n2-1)+2];
    K(ID,ID) = K(ID,ID) + k_e;
    M(ID,ID) = M(ID,ID) + m_e;
end

%% ---------------- BOUNDARY CONDITIONS (pinned-pinned) ----------------
fixedDofs = [1, 2*(nNode-1)+1];   % vertical DOF at first and last node fixed
allDofs = 1:ndof;
freeDofs = setdiff(allDofs, fixedDofs);

Kred = K(freeDofs, freeDofs);
Mred = M(freeDofs, freeDofs);

%% ---------------- EIGENPROBLEM (modal data) ----------------
% Solve generalized eigenproblem: Kred * phi = Mred * phi * omega^2
[Phi, Dmat] = eig(Kred, Mred);
eigvals = diag(Dmat);
% numerical cleanup
eigvals(eigvals < 0) = 0;
omega_all = sqrt(eigvals);    % rad/s
[omega_sorted, idxsort] = sort(omega_all);
freq_sorted = omega_sorted / (2*pi);

fprintf('First three modal frequencies (Hz):\n');
for i = 1:min(6,length(freq_sorted))
    fprintf(' mode %d:  %.6f Hz\n', i, freq_sorted(i));
end

%% ---------------- RAYLEIGH DAMPING (match modes 1 & 2) ---------------
zeta1 = 0.05; zeta2 = 0.09;
omega1 = omega_sorted(1);
omega2 = omega_sorted(2);
A_mat = [1/omega1, omega1; 1/omega2, omega2];
b_vec = [2*zeta1; 2*zeta2];
alpha_beta = A_mat \ b_vec;
alpha_R = alpha_beta(1);
beta_R  = alpha_beta(2);
C = alpha_R * M + beta_R * K;       % full damping matrix
Cred = C(freeDofs, freeDofs);        % reduced damping

fprintf('\nRayleigh damping coefficients:\n');
fprintf(' alpha_R = %.12g  (1/s)\n', alpha_R);
fprintf(' beta_R  = %.12g  (s)\n', beta_R);

%% ---------------- SELECT TIME STEP h ----------------
mode_of_interest = min(mode_of_interest, numel(omega_sorted));
mode_of_interest = max(mode_of_interest, 1);
fi = omega_sorted(mode_of_interest) / (2*pi);  % Hz
Ti = 1 / fi;
h = Ti / points_per_period;  % recommended time step
% small safety: don't let h be 0
if ~isfinite(h) || h <= 0
    error('Computed time step h is invalid. Check modal data.');
end
fprintf('\nTime step selection based on mode %d: f=%.6f Hz, T=%.6e s\n', mode_of_interest, fi, Ti);
fprintf('Recommended time step h = T/%d = %.6e s\n', points_per_period, h);

% build time vector
t = 0:h:t_end;
nSteps = length(t);
fprintf(' Number of time steps: %d (t_end = %.3f s)\n', nSteps, t_end);

%% --------------- BUILD TIME-VARYING NODAL FORCES (reduced DOFs) -------------
mid_node = ceil(nNode/2);
dof_mid_v = 2*(mid_node-1) + 1;    % global vertical DOF index at mid node
% Pre-allocate
F_time = zeros(length(freeDofs), nSteps);

for k = 1:nSteps
    tk = t(k);
    if tk <= t_pulse
        Pdyn = P0 * (1 - tk / t_pulse);
    else
        Pdyn = 0;
    end
    Ptotal = P_static + Pdyn;
    Ffull = zeros(ndof,1);
    Ffull(dof_mid_v) = -Ptotal;   % negative downward (sign convention)
    F_time(:,k) = Ffull(freeDofs);
end

%% ---------------- INITIAL CONDITIONS ----------------
u = zeros(length(freeDofs),1);  % initial reduced displacement
v = zeros(length(freeDofs),1);  % initial reduced velocity
% initial acceleration
a = Mred \ (F_time(:,1) - Cred*v - Kred*u);

%% ---------------- NEWMARK PARAMETERS & PRECOMPUTE ----------------
beta = 1/4; gamma = 1/2;
a0 = 1/(beta*h^2);
a1 = gamma/(beta*h);
% a2..a5 not needed explicitly below but defined for completeness
a2 = 1/(beta*h);
a3 = 1/(2*beta) - 1;
a4 = gamma/beta - 1;
a5 = h*(gamma/(2*beta) - 1);

Keff = Kred + a0*Mred + a1*Cred;   % constant effective stiffness
% factorize Keff
[Llu,Ulu,Plu] = lu(Keff);

% storage for outputs at mid node
u_mid = zeros(1,nSteps);
theta_mid = zeros(1,nSteps);
idx_mid_reduced = find(freeDofs == dof_mid_v);           % reduced index for mid vertical
dof_mid_theta = dof_mid_v + 1;
idx_mid_theta_reduced = find(freeDofs == dof_mid_theta); % reduced index for mid rotation (likely present)

% store initial response
if ~isempty(idx_mid_reduced), u_mid(1) = u(idx_mid_reduced); end
if ~isempty(idx_mid_theta_reduced), theta_mid(1) = u(idx_mid_theta_reduced); end

fprintf('\nStarting Newmark integration (beta=1/4,gamma=1/2)...\n');
tic;
for k = 1:nSteps-1
    % predictors
    u_hat = u + h*v + (h^2/2)*(1-2*beta)*a;
    v_hat = v + h*(1-gamma)*a;
    % effective RHS at n+1
    RHS = F_time(:,k+1) + Mred*(a0*u_hat) + Cred*(a1*u_hat);
    % solve for u_new: Keff * u_new = RHS
    y = Plu * RHS;
    u_new = Ulu \ (Llu \ y);
    % accelerations and velocities
    a_new = a0*(u_new - u_hat);
    v_new = v_hat + h*gamma*a_new;
    % store mid values
    if ~isempty(idx_mid_reduced), u_mid(k+1) = u_new(idx_mid_reduced); end
    if ~isempty(idx_mid_theta_reduced), theta_mid(k+1) = u_new(idx_mid_theta_reduced); end
    % update for next step
    u = u_new; v = v_new; a = a_new;
end
elapsed = toc;
fprintf('Newmark integration finished in %.3f s (CPU time)\n', elapsed);

%% ---------------- STATIC VALIDATION (if P_static ~= 0) ----------------
Fstatic_full = zeros(ndof,1);
Fstatic_full(dof_mid_v) = -P_static;
Fstatic_red = Fstatic_full(freeDofs);
if P_static ~= 0
    u_static_red = Kred \ Fstatic_red;
    if ~isempty(idx_mid_reduced)
        u_mid_static = u_static_red(idx_mid_reduced);
    else
        u_mid_static = 0;
    end
    fprintf('\nStatic mid displacement under P_static = %.3f N : %.6e m\n', P_static, u_mid_static);
    fprintf('Final mid displacement (t = %.2f s): %.6e m\n', t(end), u_mid(end));
    fprintf('Relative difference final vs static: %.3f %%\n', 100*(u_mid(end)-u_mid_static)/u_mid_static);
else
    fprintf('\nP_static = 0 (no static reference). Final mid displacement = %.6e m\n', u_mid(end));
end

%% ---------------- PLOTS -----------------------------------------
figure('Units','normalized','Position',[0.1 0.1 0.6 0.6]);
subplot(2,1,1);
plot(t, u_mid, 'LineWidth', 1.4);
xlabel('Time (s)'); ylabel('Mid vertical displacement (m)');
title('Time history of midspan vertical displacement');
grid on;

subplot(2,1,2);
plot(t, theta_mid, 'LineWidth', 1.4);
xlabel('Time (s)'); ylabel('Mid rotation (rad)');
title('Time history of midspan rotation');
grid on;

%% ---------------- SIMPLE ANIMATION (optional) -------------------------
if animateFlag
    fprintf('Building animation frames (sampling every few time steps)...\n');
    nSave = max(1, round(nSteps/100)); % aim for ~100 frames or fewer
    frames = {};
    % Re-run integration only to sample saved frames (cheap if nSave large)
    u = zeros(length(freeDofs),1); v = zeros(length(freeDofs),1);
    a = Mred \ (F_time(:,1) - Cred*v - Kred*u);
    frameIndex = 0;
    for k = 1:nSteps-1
        u_hat = u + h*v + (h^2/2)*(1-2*beta)*a;
        v_hat = v + h*(1-gamma)*a;
        RHS = F_time(:,k+1) + Mred*(a0*u_hat) + Cred*(a1*u_hat);
        y = Plu * RHS;
        u_new = Ulu \ (Llu \ y);
        a_new = a0*(u_new - u_hat);
        v_new = v_hat + h*gamma*a_new;
        u = u_new; v = v_new; a = a_new;
        if mod(k, nSave) == 0
            fullDisp = zeros(ndof,1);
            fullDisp(freeDofs) = u;
            nodal_v = fullDisp(1:2:end);  % vertical DOFs at nodes
            x = linspace(0,L,nNode);
            frameIndex = frameIndex + 1;
            frames{frameIndex} = struct('x', x, 'v', nodal_v);
        end
    end
    % Plot animation and optionally save video
    fig = figure('Name','Beam Motion Animation','Units','normalized','Position',[0.1 0.1 0.6 0.5]);
    ax = axes(fig);
    if saveVideo
        vw = VideoWriter('beam_motion.mp4','MPEG-4');
        vw.FrameRate = 15;
        open(vw);
    end
    % determine y-limits from first frame (reasonable bounds)
    if ~isempty(frames)
        vmin = min(frames{1}.v); vmax = max(frames{1}.v);
        yrange = vmax - vmin;
        ylim([vmin-0.2*yrange, vmax+0.2*yrange]);
    end
    for k = 1:length(frames)
        plot(frames{k}.x / L, frames{k}.v, '-o','LineWidth',1.5,'MarkerSize',4);
        xlabel('x / L'); ylabel('vertical displacement (m)');
        title(sprintf('Beam motion (frame %d / %d)', k, length(frames)));
        grid on; drawnow;
        if saveVideo
            frame = getframe(fig);
            writeVideo(vw, frame);
        else
            pause(0.02);
        end
    end
    if saveVideo, close(vw); fprintf('Saved animation to beam_motion.mp4\n'); end
end

fprintf('\nAll done. Adjust P0, P_static, t_pulse, nElem, mode_of_interest, points_per_period as desired.\n');
