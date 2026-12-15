function dsps = fn_2d_fluid_greens_function(matl, load_frc_nds, load_frc_wts, time, load_frcs, mon_dsp_nds)
%SUMMARY
%   Returns "displacement" in fluid ay mon_nds when "force" applied at
%   frc_nds. Used on fluid coupling simulations.
%INPUTS
%   matl - standard BristolFE material structure (must be fluid)
%   load_frc_nds - n_frc_nds x 2
%   load_frc_wts - [] or n_frc_nds x 1
%   time - 1 x n_t 
%   load_frcs - 1 x n_t or n_frc_nds x n_t
%   mon_nds - n_mon_nds x 2
%OUTPUT
%   dsps - n_mon_nds x n_t
%--------------------------------------------------------------------------
n_dims = 2;
n_frc_nds = size(load_frc_nds, 1);
n_mon_nds = size(mon_dsp_nds, 1);
n_t = numel(time);
dsps = zeros(n_mon_nds, n_t);

if isempty(load_frc_wts)
    load_frc_wts = ones(n_frc_nds, 1);
end
if size(load_frcs, 1) == 1
    load_frcs = repmat(load_frcs, [n_frc_nds, 1]);
end

[c,~] = fn_vels_from_matl_def(matl);

%distance between every forcing and monitoring point
r = zeros(n_frc_nds, n_mon_nds);
for i = 1:n_dims
    r = r + (load_frc_nds(:, i) - mon_dsp_nds(:, i)') .^ 2;
end
r = sqrt(r);
res = zeros(size(r, 1), size(r,2), numel(time));

%Transit times
% t = d / cL;
ct = permute(time(:) * c, [2,3,1]);

%Get the GFs (these are for impulse excitation)
% gf = fn_heaviside(ct - r) ./ (2 * pi * c * sqrt(ct .^ 2 - r .^ 2));

gf = -fn_green2d(r, time, c) * matl.rho;

dsps = zeros(size(gf));

for i = 1:n_frc_nds
    dsps(i,:,:) = fn_convolve(load_frcs(i, :), squeeze(gf(i,:,:)), 2, []);
end

%Still need to deal with weights and check all cases work
dsps = squeeze(dsps);
end

% function h = fn_heaviside(x)
% h = x > 0;
% h(x == 0) = 0.5;
% end

function g = fn_green2d(r, t, c)

    % r: n1 x n2 matrix of distances (strictly positive)
    % t: n3 x 1 vector of regularly spaced times
    % c: wave speed
    % g: n1 x n2 x n3 array

    dt = t(2) - t(1);

    tau = r / c;

    % Reshape for implicit expansion
    tau = reshape(tau, size(r,1), size(r,2), 1);
    tp = reshape(t + dt/2, 1, 1, []);
    tm = reshape(t - dt/2, 1, 1, []);

    % Evaluate integrated Green's function at bin boundaries
    % max(...,1) ensures zero contribution before arrival
    % and avoids invalid acosh arguments

    Fp = acosh(max(tp ./ tau, 1));
    Fm = acosh(max(tm ./ tau, 1));

    g = (Fp - Fm) / (2*pi);

end