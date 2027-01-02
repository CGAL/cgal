#!/bin/bash

set -euo pipefail

markdown_escape()
{
    printf '%s' "$1" | tr '\r\n' '  ' | sed 's/[][\\`*_()|<>&!]/\\&/g'
}

url_path_escape()
{
    jq -nr --arg path "$1" '$path | split("/") | map(@uri) | join("/")'
}

actualdate=$EPOCHSECONDS
printf '| repo | workflow | branch | event | runs on | status of last run | state | annotation | date | date since last runs |\n'
printf '| :--: | :------: | :----: | :---: | :-----: | :----------------: | :---: | :--------: | :--: | :------------------: |\n'

repos=$(gh api orgs/CGAL/repos --paginate --jq '.[].full_name')
for repo in $repos
do
    if [[ "$repo" = *dev* ]] || [ "$repo" = "CGAL/CNRS" ] || [ "$repo" = "CGAL/GeometryFactory" ]; then
        continue
    fi

    default_branch=$(gh api "repos/$repo" --jq '.default_branch')
    workflows=$(gh api "repos/$repo/actions/workflows" --paginate --slurp | jq '[.[].workflows[]]')
    workflows_count=$(jq 'length' <<< "$workflows")
    for ((i = 0; i < workflows_count; i++))
    do
        workflow_id=$(jq -r ".[$i].id" <<< "$workflows")
        workflows_state=$(jq -r ".[$i].state" <<< "$workflows")
        if [ "$workflows_state" = "disabled" ] || [ "$workflows_state" = "disabled_manually" ]; then
            continue
        fi

        workflow_runs=$(gh api "repos/$repo/actions/workflows/$workflow_id/runs")
        if [ "$(jq '.workflow_runs | length' <<< "$workflow_runs")" = "0" ]; then
            continue
        fi
        workflows_name=$(jq -r '.workflow_runs[0].name // "Unknown"' <<< "$workflow_runs")
        workflows_status=$(jq -r '.workflow_runs[0].status // "-"' <<< "$workflow_runs")
        workflows_conclusion=$(jq -r '.workflow_runs[0].conclusion // "-"' <<< "$workflow_runs")
        workflows_start=$(jq -r '.workflow_runs[0].run_started_at // "-"' <<< "$workflow_runs")
        workflows_on=$(jq -r '.workflow_runs[0].event // "-"' <<< "$workflow_runs")
        workflows_path=$(jq -r '.workflow_runs[0].path // ""' <<< "$workflow_runs")
        workflows_branch=$(jq -r '.workflow_runs[0].head_branch // "-"' <<< "$workflow_runs")
        workflows_run_id=$(jq -r '.workflow_runs[0].id // ""' <<< "$workflow_runs")
        workflows_checksuite_id=$(jq -r '.workflow_runs[0].check_suite_id // ""' <<< "$workflow_runs")

        workflows_annotation_level="-"
        if [ -n "$workflows_checksuite_id" ]; then
            workflows_check_runs=$(gh api "repos/$repo/check-suites/$workflows_checksuite_id/check-runs")
            workflows_check_runs_id=$(jq -r '.check_runs[0].id // ""' <<< "$workflows_check_runs")
            if [ -n "$workflows_check_runs_id" ]; then
                workflows_check_runs_annotation=$(gh api "repos/$repo/check-runs/$workflows_check_runs_id/annotations")
                workflows_annotation_level=$(jq -r '.[].annotation_level' <<< "$workflows_check_runs_annotation" | tr '\n' ' ')
                workflows_annotation_level=${workflows_annotation_level:-"-"}
            fi
        fi

        workflows_event=""
        if [ -n "$workflows_path" ]; then
            for trigger in $(curl --silent "https://raw.githubusercontent.com/$repo/$default_branch/$workflows_path" | yq '.on' | grep -v '  .*'); do
                if [ "$trigger" != "-" ]; then
                    if [ -n "$workflows_event" ]; then
                        workflows_event+=", "
                    fi
                    workflows_event+="$(markdown_escape "$trigger")"
                fi
            done
        fi

        workflows_yml="${workflows_path##*.github/}"
        repo_url="https://github.com/$(url_path_escape "$repo")"
        workflow_url="$repo_url/actions/$(url_path_escape "$workflows_yml")"
        run_url="$repo_url/actions/runs/$(url_path_escape "$workflows_run_id")"

        age="-"
        if [ "$workflows_start" != "-" ]; then
            workflows_date=$(date --date="$workflows_start" +%s)
            age="$(((actualdate - workflows_date) / 86400)) days"
        fi
        printf '| [%s](%s) | [%s](%s) | %s | %s | %s | [%s](%s) | %s | %s | %s | %s |\n' \
            "$(markdown_escape "$repo")" "$repo_url" "$(markdown_escape "$workflows_name")" "$workflow_url" \
            "$(markdown_escape "$workflows_branch")" "$workflows_event" "$(markdown_escape "$workflows_on")" \
            "$(markdown_escape "$workflows_status - $workflows_conclusion")" "$run_url" \
            "$(markdown_escape "$workflows_state")" "$(markdown_escape "$workflows_annotation_level")" \
            "$(markdown_escape "$workflows_start")" "$age"
    done
done

printf '\n| repo | dependabot |\n| :--: | :--------: |\n'
for repo in $repos
do
    if [[ "$repo" = *dev* ]] || [ "$repo" = "CGAL/CNRS" ] || [ "$repo" = "CGAL/GeometryFactory" ]; then
        continue
    fi

    workflows=$(gh api "repos/$repo/actions/workflows")
    workflows_count=$(jq '.total_count' <<< "$workflows")
    if [ "$workflows_count" != "0" ]; then
        default_branch=$(gh api "repos/$repo" --jq '.default_branch')
        dependabot=$(curl --silent "https://raw.githubusercontent.com/$repo/$default_branch/.github/dependabot.yml")
        dependabot_exists="yes"
        if [ "$dependabot" = "404: Not Found" ] || [ -z "$dependabot" ]; then
            dependabot_exists="no"
        fi
        printf '| %s | %s |\n' "$(markdown_escape "$repo")" "$dependabot_exists"
    fi
done
