function F = read_log_lines(file, prefix)
% ============================================================
% READ_LOG_LINES  Fields of all lines of a log file that start with
%                 prefix (header lines containing 'dataset' are
%                 skipped). Returns a cell array (lines x fields)
%                 without the prefix field.
% ============================================================
txt = strsplit(fileread(file), {"\r\n", "\n", "\r"});
F = {};
for k = 1:numel(txt)
    L = strtrim(txt{k});
    if strncmp(L, prefix, numel(prefix)) && isempty(strfind(L, 'dataset'))
        p = strsplit(L, ',');
        p = p(2:end);
        F(end+1, 1:numel(p)) = p; %#ok<AGROW>
    end
end
end
