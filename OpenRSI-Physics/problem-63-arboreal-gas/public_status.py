from datetime import datetime, timezone
import json
from pathlib import Path
import re
from urllib.request import Request, urlopen


def get(url):
    with urlopen(Request(url,headers={"User-Agent":"OpenRSI-problem-comparison"}),timeout=30) as response:
        return json.load(response)


def main():
    base="https://openrsi.foundation/openrsi-physics"
    problems=get(base+"/data/commons.json")["problems"]
    task=next(p for p in problems if p["no"]==63)
    assert task["id"]=="frontier-arboreal-gas-correlation"
    tasks=get(base+"/data/tasks.json")
    if isinstance(tasks,dict):tasks=tasks["tasks"]
    row=next(p for p in tasks if p["id"]==task["id"])
    issues=[]
    gh="https://api.github.com/repos/OpenRSI-Foundation/physics-commons/issues"
    for page in range(1,20):
        batch=get(f"{gh}?state=all&per_page=100&page={page}")
        issues.extend(i for i in batch if "pull_request" not in i)
        if len(batch)<100:break
    pattern=re.compile(r"\bproblem\s*(?:#\s*)?63\b|arboreal|forest covariance|weighted wheel|edge correlation",re.I)
    matches=[{"number":i["number"],"url":i["html_url"],"title":i["title"],"state":i["state"]}
             for i in issues if pattern.search(i["title"]) or task["id"] in (i.get("body") or "")]
    external=get("https://api.github.com/repos/QuantumBFS/quantum.harness/issues/251")
    results = row["our_results"]
    if not all(s in results for s in ["GPT-6.1 Sol", "GPT-6.2 Astra", "K7", "cycle rank at most 6", "15 edges"]) or len(re.findall(r"L0, score 0", results)) != 2:
        raise ValueError("Organizer results changed. Read the primary comparison and update the extraction.")
    snapshot = {
        "checked_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "problem_number": task["no"], "id": task["id"], "title": task["title"],
        "status": task["status"], "in_openphysics_bench": task["in_openphysics_bench"],
        "task_card_url": base + "/data/commons.json", "public_task_url": base + "/data/tasks.json",
        "organizer_reported_runs": [{"model": model, "milestone": "L0", "score": 0} for model in ["GPT-6.1 Sol", "GPT-6.2 Astra"]],
        "organizer_reported_finite_exclusions": {"run": "GPT-6.2 Astra", "complete_graph_order": 7, "cycle_rank_up_to": 6, "edge_count_up_to": 15},
        "issue_inventory": {"count":len(issues), "max_no":max(i["number"] for i in issues), "matches":matches},
        "upstream_issue": {"url":external["html_url"], "title":external["title"], "state":external["state"]},
    }
    Path(__file__).with_name("official-and-issues.json").write_text(json.dumps(snapshot,ensure_ascii=False,indent=2)+"\n",encoding="utf8")
    print(ascii((task["title"],snapshot["issue_inventory"],snapshot["upstream_issue"],snapshot["checked_at"])))


if __name__=="__main__": main()
