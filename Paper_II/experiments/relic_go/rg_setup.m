function here = rg_setup()
%RG_SETUP Paths of RELIC-GO (relic or modern seawater: operator bounds for the origin of chloride).
%   lib/ holds the code of RELIC-GO, the variable-density step (vdt_*) and the synthetic section (rg_sec_*);
%   chloride_fk/matlab holds the areal model of the chloride study and the grid of its sections (fkcl_vd_init).
here = fileparts(mfilename('fullpath'));
ex = fileparts(here);
addpath(here); addpath(fullfile(here, 'lib'));
addpath(fullfile(fileparts(ex), 'chloride_fk', 'matlab'));
if ~exist(fullfile(here, 'out'), 'dir'), mkdir(fullfile(here, 'out')); end   % logs and work files of every job
if exist('OCTAVE_VERSION', 'builtin') ~= 0
    warning('off', 'Octave:shadowed-function');
end
end
