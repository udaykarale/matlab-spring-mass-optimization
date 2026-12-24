%% Mass optimization of a Formula Student rear suspension coil spring
% AML7010 Computer Aided Engineering Design, IIT Delhi (Nov 2026)
% Minimises spring mass at a fixed spring rate, subject to a nominal
% shear limit, for integer turn counts N = 9, 10, 11.
% Design vector x = [d, D] (mm) at each fixed N.

clear; clc;

%% Inputs
rho      = 7.85e-6;   % wire density, kg/mm^3
G        = 79000;     % shear modulus, N/mm^2
Lf       = 140;       % free length, mm
kt       = 64.443;    % target spring rate, N/mm
Fs       = 1208.3;    % design spring force, N
tauAllow = 600;       % allowable nominal shear, MPa
dLim     = [8 10];    % wire diameter bounds, mm
DLim     = [45 48];   % mean diameter bounds, mm
Nlist    = [9 10 11]; % allowed turn counts
D0       = 46.5;      % initial mean diameter, mm

%% Model
mass  = @(x,N) rho*pi*x(1)^2/4 * sqrt((pi*x(2)*N)^2 + Lf^2);
rate  = @(x,N) G*x(1)^4 / (8*x(2)^3*N);
shear = @(x)   8*Fs*x(2) / (pi*x(1)^3);

opts = optimoptions('fmincon','Algorithm','sqp','Display','off', ...
    'ConstraintTolerance',1e-10,'OptimalityTolerance',1e-10);

res = nan(numel(Nlist),8);   % N d D pitch mass shear clearance exitflag
for i = 1:numel(Nlist)
    N  = Nlist(i);
    d0 = min(max((8*kt*D0^3*N/G)^(1/4), dLim(1)), dLim(2));
    nonlcon = @(x) deal(shear(x) - tauAllow, rate(x,N) - kt);
    [x,m,flag] = fmincon(@(x) mass(x,N), [d0 D0], [],[],[],[], ...
        [dLim(1) DLim(1)], [dLim(2) DLim(2)], nonlcon, opts);
    ok = flag > 0 && abs(rate(x,N)-kt) <= 1e-6 && shear(x) <= tauAllow;
    clr = Lf - Fs/kt - N*x(1);           % coil-bind clearance, mm
    res(i,:) = [N x(1) x(2) Lf/N m shear(x) clr ok];
end

%% Results
T = array2table(res(:,1:7), 'VariableNames', ...
    {'N','d_mm','D_mm','Pitch_mm','Mass_kg','Shear_MPa','Clearance_mm'});
disp(T)

feasible = res(res(:,8)==1,:);
[~,j] = min(feasible(:,5));
best = feasible(j,:);
fprintf('Selected: N = %d, d = %.4f mm, D = %.2f mm, mass = %.5f kg\n', ...
    best(1), best(2), best(3), best(5));

% Comparison with the original Rear Spring 2 (N = 11, d = 9 mm, D = 45 mm)
m0 = mass([9 45],11);
fprintf('Original mass = %.5f kg, reduction = %.2f %%\n', m0, 100*(m0-best(5))/m0);

%% Plot 1: optimum mass for each turn count
figure('Name','Optimum mass vs turn count');
bar(res(:,1), res(:,5), 0.5);
hold on;
bar(best(1), best(5), 0.5, 'FaceColor', [0.85 0.2 0.2]);
yline(m0, '--k', sprintf('Original 11-turn spring (%.3f kg)', m0));
xlabel('Turn count, N'); ylabel('Spring mass (kg)');
title('Minimum mass at the target stiffness');
grid on; hold off;

%% Plot 2: mass vs stiffness over a 54-point design grid
dGrid = linspace(dLim(1), dLim(2), 6);
DGrid = [45 46.5 48];
k = []; m = []; tau = [];
for N = Nlist
    for D = DGrid
        for d = dGrid
            k(end+1)   = rate([d D], N);   %#ok<SAGROW>
            m(end+1)   = mass([d D], N);   %#ok<SAGROW>
            tau(end+1) = shear([d D]);     %#ok<SAGROW>
        end
    end
end
ok = abs(k - kt)/kt <= 0.02 & tau <= tauAllow;   % within +/-2% of target and stress limit

figure('Name','Mass vs stiffness');
scatter(k(~ok), m(~ok), 30, [0.6 0.6 0.6], 'filled'); hold on;
scatter(k(ok),  m(ok),  40, 'b', 'filled');
plot(rate(best(2:3), best(1)), best(5), 'rp', 'MarkerSize', 14, 'MarkerFaceColor', 'r');
xline(kt, '--k', 'Target stiffness');
xlabel('Spring rate (N/mm)'); ylabel('Spring mass (kg)');
legend('Other grid points', 'Within 2% and stress limit', 'Lagrange optimum', 'Location', 'best');
title('Design grid: mass vs stiffness');
grid on; hold off;
