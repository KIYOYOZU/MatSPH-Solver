function ensure_mex_compiled(src_path, out_name, build_dir)
% ENSURE_MEX_COMPILED 确保 MEX 模块已编译
%
% 输入:
%   src_path  - MEX 源码路径
%   out_name  - 输出文件名（不含扩展名）
%   build_dir - 编译输出目录

    if ~exist(src_path, 'file')
        error('MEX 源码不存在: %s', src_path);
    end

    out_bin = fullfile(build_dir, [out_name, '.', mexext]);
    need_compile = ~exist(out_bin, 'file');
    if ~need_compile
        src_info = dir(src_path);
        bin_info = dir(out_bin);
        need_compile = src_info.datenum > bin_info.datenum;
    end

    if ~need_compile
        return;
    end

    fprintf('编译 MEX: %s\n', out_name);
    try
        if ispc
            mex('-R2018a', '-O', 'COMPFLAGS="$COMPFLAGS /openmp"', ...
                '-output', out_name, '-outdir', build_dir, src_path);
        else
            mex('-R2018a', '-O', ...
                'CFLAGS="$CFLAGS -fopenmp"', ...
                'LDFLAGS="$LDFLAGS -fopenmp"', ...
                '-output', out_name, '-outdir', build_dir, src_path);
        end
    catch ME
        error('编译 %s 失败: %s', out_name, ME.message);
    end

    if ~exist(out_bin, 'file')
        error('编译后未生成: %s', out_bin);
    end
end
