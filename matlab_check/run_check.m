% Runs the laboratory's fitting routine on the ten spectra exported by the Python code and writes matlab_results.csv.
% Then, in Python:  python compare.py
% Needs the Symbolic Math Toolbox (as the original routine does).
names = strtrim(splitlines(fileread('spectra.txt'))); names = names(~cellfun(@isempty, names));
out = zeros(numel(names), 7);
for i = 1:numel(names)
    d = readmatrix([names{i} '.csv']);             % columns omega, ReZ, ImZ (header skipped)
    W = d(:,1).'; Z = (d(:,2) + 1j*d(:,3)).';      % row vectors, as in the original code
    out(i,:) = lab_fit_WZ(W, Z);
end
T = array2table(out, 'VariableNames', {'f_start','Rs','R1','Q1','gamma1','Q2','gamma2'});
T.spectrum = names;
writetable(T, 'matlab_results.csv');
disp(T)
