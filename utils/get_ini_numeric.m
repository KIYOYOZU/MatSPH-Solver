function value = get_ini_numeric(cfg, section, key, default_value)
% GET_INI_NUMERIC 从 INI 配置中获取数值
%
% 输入:
%   cfg           - 配置结构体
%   section       - 段名
%   key           - 键名
%   default_value - 默认值(可选)
%
% 输出:
%   value   - 数值

    if nargin < 4
        % 无默认值,必须存在
        if ~isfield(cfg, section)
            error('缺少段: [%s]', section);
        end
        if ~isfield(cfg.(section), key)
            error('缺少键: [%s].%s', section, key);
        end
        value = cfg.(section).(key);
    else
        % 有默认值,不存在时返回默认值
        if ~isfield(cfg, section) || ~isfield(cfg.(section), key)
            value = default_value;
            return;
        end
        value = cfg.(section).(key);
    end

    if ~(isnumeric(value) && isscalar(value) && isfinite(value))
        error('键 [%s].%s 不是有效数值。', section, key);
    end
end
