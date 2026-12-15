function [mod, matls, el_types, steps, fe_options, params] = mod_2d_fluid_greens_function_test(params)

%By default, this model uses predictor-corrector (pc) solver mode which is
%the fastest, but not guaranteed to be stable.

%What to include in model
default_params.include_absorbing_boundary = 1;

%Geometric description of model
default_params.model_radius = 20e-3;
default_params.els_per_wavelength = 10;
default_params.abs_bdry_thickness_in_wavelengths = 1;

%Element types to use
default_params.element_shape = 'tri';

%Fluid material properties
default_params.fluid_name = 'water';

%Details of input signal
default_params.centre_freq = 1e6;
default_params.no_cycles = 5;
%Run for long enough for longitudinal waves to travel this many radii of model
default_params.max_time_multiplier = 2; 
default_params.safety_factor = 1.5;

default_params.fe_options_field_output_every_n_frames = 1;
default_params.fe_options_solver_mode = 'exp';

%--------------------------------------------------------------------------
params = fn_set_default_fields(params, default_params);
fe_options = fn_set_fe_options_from_params(params);

el_types = fn_2d_el_types();

%Define the materials in use
matl1_i = 1;
matls{matl1_i} = fn_material_library(params.fluid_name);

%Define shape of model
bdry_pts = [
    -1, -1
    -1,  1
     1,  1
     1, -1] * params.model_radius;

%Work out element and time-step size
params.el_size = fn_get_suitable_el_size(matls, params.centre_freq, params.els_per_wavelength);
time_step = fn_get_suitable_time_step(matls, params.el_size, params.safety_factor);

%Create the nodes and elements of the mesh
switch params.element_shape
    case {'tri', 'triangular'}
        el_typ_to_use_for_fluid = 'AC2D3';
    case {'quad', 'rect', 'quadrilateral', 'rectangle', 'rectangular'}
        el_typ_to_use_for_fluid = 'AC2D4';
    otherwise
        error('Unknown element shape')
end
mod = fn_2d_structured_mesh(bdry_pts, params.el_size, el_typ_to_use_for_fluid);
tmp = fn_find_node_nearest_to_point(mod.nds, [0, 0], params.el_size / 2);
mod.nds = mod.nds - mod.nds(tmp, :); %force centre to be at 0,0
el_types = fn_2d_el_types();

%First set material of all elements to solid material 1
mod.el_mat_i(:) = matl1_i;
mod.el_typ_i(:) = find(strcmp(el_types, el_typ_to_use_for_fluid));

%Set source direction for fluid
transducer_dof = 4; %volumetric source if fluid region is used as source will be in fluid

%Define the absorbing layer
max_wavelength = fn_estimate_max_min_wavelengths(matls, params.centre_freq);
params.abs_bdry_thickness = params.abs_bdry_thickness_in_wavelengths * max_wavelength;
if params.include_absorbing_boundary
    el_ctrs = fn_calc_element_centres(mod.nds, mod.els);
    el_rad = sqrt(sum(el_ctrs .^ 2, 2));
    mod.el_abs_i = (el_rad - (params.model_radius - params.abs_bdry_thickness)) / params.abs_bdry_thickness;
    mod.el_abs_i(mod.el_abs_i < 0) = 0;
    mod.el_abs_i(mod.el_abs_i > 1) = 1;
else
    params.abs_bdry_thickness = 0;
end

%Run for long enough for longitudinal waves to travel 3 lengths of model
[vel1, ~] = fn_estimate_max_min_vels(matls{matl1_i});
max_time = params.model_radius / vel1 * params.max_time_multiplier;

%Identify nodes along the source line to say where the loading will be 
%when FE model is run
%Define a line along which sources will be placed to excite waves and
%monitoring points will monitor them (in this case they are the same, so it
steps{1}.load.frc_nds = fn_find_node_nearest_to_point(mod.nds, [0, 0], params.el_size / 2);
steps{1}.load.frc_dfs = ones(size(steps{1}.load.frc_nds)) * transducer_dof;
steps{1}.load.frc_wts = ones(1, numel(steps{1}.load.frc_nds));

steps{1}.load.time = 0: time_step:  max_time;
if params.no_cycles
    steps{1}.load.frcs = fn_gaussian_pulse(steps{1}.load.time, params.centre_freq, params.no_cycles);
else
    steps{1}.load.frcs = zeros(1, numel(steps{1}.load.time));
    steps{1}.load.frcs(1) = 1;
end

%Also record displacement history at same points (NB there is no reason why
%these have to be same as forcing points)
steps{1}.mon.dsp_nds = fn_find_nodes_nearest_to_line(mod.nds, [params.el_size * 2, 0], [params.model_radius - params.abs_bdry_thickness, 0], params.el_size / 2);
steps{1}.mon.dsp_dfs = ones(size(steps{1}.mon.dsp_nds)) * transducer_dof;

end

