function cfg = parse_ini(filename)
% PARSE_INI 解析 INI 配置文件
%
% 输入:
%   filename - INI 文件路径
%
% 输出:
%   cfg      - 配置结构体

    if ~exist(filename, 'file')
        error('配置文件不存在: %s', filename);
    end

    text = fileread(filename);
    lines = regexp(text, '\r\n|\n|\r', 'split');
    cfg = struct();
    section = '';

    for i = 1:numel(lines)
        line = strtrim(lines{i});
        if isempty(line)
            continue;
        end
        if startsWith(line, ';') || startsWith(line, '#')
            continue;
        end
        if startsWith(line, '[') && endsWith(line, ']')
            section = strtrim(line(2:end-1));
            if ~isvarname(section)
                error('INI 段名非法: %s', section);
            end
            if ~isfield(cfg, section)
                cfg.(section) = struct();
            end
            continue;
        end

        eq_pos = strfind(line, '=');
        if isempty(eq_pos)
            continue;
        end
        key = strtrim(line(1:eq_pos(1)-1));
        val_raw = strtrim(line(eq_pos(1)+1:end));

        val_raw = regexprep(val_raw, '[;#].*$', '');
        val_raw = strtrim(val_raw);
        if isempty(section)
            error('INI 键值不在任何段内: %s', line);
        end
        if ~isvarname(key)
            error('INI 键名非法: %s', key);
        end

        num_val = str2double(val_raw);
        if ~isnan(num_val)
            cfg.(section).(key) = num_val;
        else
            cfg.(section).(key) = val_raw;
        end
    end
end
