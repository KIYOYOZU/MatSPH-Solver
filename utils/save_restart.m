function save_restart(restart_path, config_signature, state)
% SAVE_RESTART 保存重启文件
%
% 输入:
%   restart_path      - 重启文件路径
%   config_signature  - 配置签名
%   state             - 状态结构体

    save(restart_path, 'state', 'config_signature', '-v7.3');
end
