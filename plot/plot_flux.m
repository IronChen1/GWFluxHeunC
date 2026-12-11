function fig = plot_flux(source, executable, output)
%PLOT_FLUX Plot energy-flux magnitudes by multipole for one orbit.
%   plot_flux('kerr_generic', 'build/gwflux', 'generic.png')
%   plot_flux('modes.csv') opens a figure from existing per-mode output.
arguments
    source (1,1) string
    executable (1,1) string = ""
    output (1,1) string = ""
end

[~, name, ext] = fileparts(source);
if strcmpi(ext, ".csv")
    data = read_mode_csv(source);
    panelTitle = "Energy flux by multipole degree: " + name;
    panelLabel = strings(0);
else
    [data, panelTitle, panelLabel] = run_example(source, executable);
end
required = ["ell", "flux_inf", "flux_hor"];
if isempty(data) || ~all(ismember(required, string(data.Properties.VariableNames)))
    error('Expected a nonempty CSV with ell, flux_inf and flux_hor columns.');
end
if any(~isfinite(data{:,required}), 'all') || any(data.ell < 2 | data.ell ~= fix(data.ell))
    error('The CSV contains a nonfinite value or an invalid multipole degree.');
end

[degrees, ~, group] = unique(data.ell);
flux = abs([accumarray(group, data.flux_inf), accumarray(group, data.flux_hor)]);
useLog = any(flux > 0, 'all');
if useLog
    flux(flux == 0) = NaN;
end

if output == ""
    fig = figure('Color', 'w');
else
    fig = figure('Visible', 'off', 'WindowStyle', 'normal', 'Color', 'w');
end
ax = axes(fig, 'FontName', 'Times New Roman', 'TickLabelInterpreter', 'latex');
hold(ax, 'on');
plot(ax, degrees, flux(:,1), '-o', 'Color', [0.2536 0.4588 0.7059], ...
    'LineWidth', 1.4, 'MarkerSize', 5, 'DisplayName', 'Infinity');
plot(ax, degrees, flux(:,2), '-s', 'Color', [0.8758 0.3046 0.2941], ...
    'LineWidth', 1.4, 'MarkerSize', 5, 'DisplayName', 'Horizon');
if useLog
    ax.YScale = 'log';
end
if numel(degrees) == 1
    xticks(ax, degrees);
else
    xticks(ax, degrees(1:ceil(numel(degrees)/12):end));
end
ax.YGrid = 'on';
xlabel(ax, 'Multipole degree $\ell$', 'Interpreter', 'latex');
ylabel(ax, 'Energy-flux magnitude at fixed $\ell$', 'Interpreter', 'latex');
title(ax, panelTitle, ...
    'Interpreter', 'none', 'FontName', 'Times New Roman');
if ~isempty(panelLabel)
    subtitle(ax, panelLabel, 'Interpreter', 'latex');
end
legend(ax, 'Location', 'best', 'Box', 'off', 'Interpreter', 'none', 'FontName', 'Times New Roman');
if output ~= ""
    exportgraphics(fig, output, 'Resolution', 180);
end
end

function [data, panelTitle, panelLabel] = run_example(name, executable)
root = fileparts(fileparts(mfilename('fullpath')));
cases = readtable(fullfile(root,'examples','cases.tsv'), 'FileType', 'text', ...
    'Delimiter', '\t', 'TextType', 'string', 'VariableNamingRule', 'preserve');
row = find(cases.name == name);
if numel(row) ~= 1
    error('Unknown example "%s". Available examples: %s.', name, strjoin(cases.name, ', '));
end
panelTitle = cases.plot_title(row);
panelLabel = [cases.orbit_label(row); cases.mode_label(row)];
if ~isfile(executable)
    error('Supply the path to the compiled gwflux executable as the second argument.');
end

csvFile = [tempname '.csv'];
logFile = [tempname '.txt'];
cleanup = onCleanup(@() delete_temp(csvFile, logFile));
% Pass arguments directly. Executable and output paths may contain spaces.
[~, info] = fileattrib(char(executable));
args = split(strtrim(cases.('arguments')(row)));
cmd = javaArray('java.lang.String', numel(args) + 1);
cmd(1) = java.lang.String(info.Name);
for i = 1:numel(args)
    cmd(i + 1) = java.lang.String(char(args(i)));
end
builder = java.lang.ProcessBuilder(cmd);
builder.directory(java.io.File(root));
builder.redirectOutput(java.io.File(csvFile));
builder.redirectError(java.io.File(logFile));
process = builder.start();
status = process.waitFor();
if status ~= 0
    error('gwflux exited with status %d. %s', status, fileread(logFile));
end
data = read_mode_csv(csvFile);
end

function data = read_mode_csv(path)
% Windows PowerShell 5.1 redirects native command output as UTF-16LE.
[fid, message] = fopen(path, 'rb');
if fid < 0
    error('Could not open %s. %s', path, message);
end
closeFile = onCleanup(@() fclose(fid));
bom = fread(fid, 2, 'uint8')';
if isequal(bom, [255 254])
    encoding = 'UTF-16LE';
elseif isequal(bom, [254 255])
    encoding = 'UTF-16BE';
else
    encoding = 'UTF-8';
end
clear closeFile
data = readtable(path, 'FileType', 'text', 'Delimiter', ',', 'Encoding', encoding);
end

function delete_temp(varargin)
for i = 1:nargin
    if isfile(varargin{i})
        delete(varargin{i});
    end
end
end
