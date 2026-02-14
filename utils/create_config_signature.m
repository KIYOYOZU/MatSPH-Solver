function sig = create_config_signature(DL, DH, dp, rho0, mu, U_f, c_f, t_end, output_interval, sort_interval)
% CREATE_CONFIG_SIGNATURE 创建配置签名用于重启文件验证
%
% 输入:
%   DL, DH, dp, rho0, mu, U_f, c_f, t_end, output_interval, sort_interval - 配置参数
%
% 输出:
%   sig - 配置签名字符串

    sig = sprintf('DL=%.12g|DH=%.12g|dp=%.12g|rho0=%.12g|mu=%.12g|Uf=%.12g|cf=%.12g|t=%.12g|oi=%.12g|si=%d', ...
        DL, DH, dp, rho0, mu, U_f, c_f, t_end, output_interval, sort_interval);
end
