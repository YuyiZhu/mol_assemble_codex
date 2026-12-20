# Source from Bash or Zsh. No files or Conda environments are modified.
if [ -n "${BASH_VERSION:-}" ]; then
    _molassembly_source="${BASH_SOURCE[0]}"
elif [ -n "${ZSH_VERSION:-}" ]; then
    _molassembly_source="${(%):-%x}"
else
    printf '%s\n' '请在 Bash 或 Zsh 里使用 source 加载此文件。' >&2
    return 1
fi

_molassembly_dir="$(CDPATH='' cd -P -- "$(dirname -- "$_molassembly_source")" && pwd -P)" || return 1
unset _molassembly_source
if [ ! -f "$_molassembly_dir/run_assembly_from_control.py" ]; then
    printf '%s\n' '未找到项目 scripts/run_assembly_from_control.py。' >&2
    return 1
fi
if [ -z "${_molassembly_alias_active:-}" ] &&
    { alias python >/dev/null 2>&1 || typeset -f python >/dev/null 2>&1; }; then
    printf '%s\n' '已定义 python 别名或函数。请直接用项目入口的绝对路径。' >&2
    unset _molassembly_dir
    return 1
fi

# Never change the working directory or the Python executable selected by Conda.
molassembly_python() {
    if [ "${1:-}" = run_assembly_from_control.py ] && [ ! -e "$1" ] && [ ! -L "$1" ]; then
        shift
        command 'python' "$_molassembly_dir/run_assembly_from_control.py" "$@"
    else
        command 'python' "$@"
    fi
}

molassembly_disable() {
    unalias python
    if [ "${_molassembly_restore_aliases:-}" = yes ]; then
        shopt -u expand_aliases
    fi
    unset _molassembly_restore_aliases _molassembly_dir _molassembly_alias_active
    unset -f molassembly_python molassembly_disable
}

if [ -n "${BASH_VERSION:-}" ] && ! shopt -q expand_aliases; then
    shopt -s expand_aliases
    _molassembly_restore_aliases=yes
fi
alias python=molassembly_python
_molassembly_alias_active=yes
