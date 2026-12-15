clear all;
% close all;

%ABOUT THIS SCRIPT
%Developing immersion using standard avanced example as test case

%Uncomment one of the following model file names to determine which one
%will be used for comparison:
model_to_run = @mod_2d_fluid_greens_function_test; 

%Parameters for the model - if empty, default values for all parameters 
%will be used
params = [];

%However, any of the default parameters (see top of model file for complete 
%list in each case) can be overwritten here, e.g.
params.els_per_wavelength = 20;

params.no_cycles = 2;

%If you just want to see the model (without running it), set show_geom_only to 1
show_geom_only = 0;

%--------------------------------------------------------------------------
%DEFINE THE MODEL

%Add all Bristol FE functions to Matlab path
addpath(genpath([fileparts(mfilename('fullpath')), filesep, '..', filesep, 'code']))

%Add models subfolder to path
addpath(['.', filesep, 'models']);

%Define the model
[mod, matls, el_types, steps, fe_options, params] = model_to_run(params);

fe_options.field_output_every_n_frames = inf;

%Show the mesh and stop if requested
display_options.node_sets_to_plot(1).nd = steps{1}.load.frc_nds;
display_options.node_sets_to_plot(1).col = 'r.';
display_options.node_sets_to_plot(2).nd = steps{1}.mon.dsp_nds;
display_options.node_sets_to_plot(2).col = 'g.';
if show_geom_only
    figure;
    h_patch = fn_show_geometry(mod, matls, el_types, display_options);
    return
end

%--------------------------------------------------------------------------
%RUN THE MODEL

%This is where the model actually gets executed.
res = fn_FE_entry_point(mod, matls, el_types, steps, fe_options);

%Get the analytical results
dsps = fn_2d_fluid_greens_function(matls{1}, mod.nds(steps{1}.load.frc_nds, :), steps{1}.load.frc_wts, steps{1}.load.time, steps{1}.load.frcs, mod.nds(steps{1}.mon.dsp_nds, :));

% figure;
% subplot(1,2,1);
% imagesc(steps{1}.load.time, mod.nds(steps{1}.mon.dsp_nds, 1), res{1}.dsps)
% xlabel('Time (s)')
% 
% subplot(1,2,2);
% imagesc(steps{1}.load.time, mod.nds(steps{1}.mon.dsp_nds, 1), real(dsps))

figure;
plot(steps{1}.load.time, real(res{1}.dsps(end,:)));
hold on;
plot(steps{1}.load.time, real(dsps(end,:)));
legend('FE', 'An')

return
%--------------------------------------------------------------------------
%SHOW THE RESULTS

%Plot history output(s). For models with a weighting matrix for monitoring,
%this will be a weighted sum(s) across the monitoring nodes; for models
%that don't it will be the raw displacements from the monitoring nodes.


%Animate field output result if available
if ~isempty(res{1}.fld)
    figure;
    h_patch = fn_show_geometry(mod, matls, el_types, display_options);
    anim_options.fld_time = res{1}.fld_time;
    fn_run_animation(h_patch, res{1}.fld, anim_options);
end