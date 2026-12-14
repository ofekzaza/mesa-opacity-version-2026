# new_version run scripts — sourced from ~/.bashrc
# Makes run.sh / clean.sh / watchdog.sh (and friends) available as commands
# from anywhere, while their code lives in new_version/run_scripts/.

RUN_SCRIPTS="$HOME/Documents/mesa/mesa-work/new_version/run_scripts"

if [ -d "$RUN_SCRIPTS" ]; then
    case ":$PATH:" in
        *":$RUN_SCRIPTS:"*) ;;
        *) export PATH="$RUN_SCRIPTS:$PATH" ;;
    esac
fi
