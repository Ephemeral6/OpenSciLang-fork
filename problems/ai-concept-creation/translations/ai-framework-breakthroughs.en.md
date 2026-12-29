# How Can We Measure an Agent’s Capacity for Independent Cognitive Breakthroughs?

## Background

How can we measure whether an agent can reach a higher level of cognition on its own when we do not even know what that level is?

Someone who understands functions can use the concept to construct a hundred new functions. Now go back to a time before anyone had thought of functions. How could researchers then have recognized that an agent had found a common way to describe many apparently unrelated correspondences? By the time they could write “invent functions” into the test, the researchers themselves would already have taken the crucial step.

Today we face the next breakthrough, one we cannot yet name. It might change how an agent sees a problem or even which questions it can ask. What form will it take? Can human language express it? Perhaps it has already happened and the agent’s scores on every existing test have stayed exactly the same.

The hardest case arises after the experiment ends. An agent may have moved beyond its existing framework while the evaluator still cannot understand what it is doing and perhaps never will. Even if we can confirm one of its predictions, how can we tell whether it drew on an insight it just developed or on a method it learned during training and put to use for the first time today?

[Chollet (2019)](https://arxiv.org/abs/1911.01547) discussed how prior knowledge and experience affect skill measurement. DreamCoder, developed by [Ellis et al. (2020)](https://arxiv.org/abs/2006.08381), extracts reusable abstractions from programs that solve problems. [Wu et al. (2024)](https://aclanthology.org/2024.naacl-long.102/) observed a drop in language model performance when they changed default task assumptions. These lines of research point to a shared experimental difficulty. Waiting until training ends to generate a problem reduces the chance that the model has seen that exact problem. Even for a wholly new problem, the tools for thinking about it may have formed during pretraining.

## Goals

**Explore the upper limits of an agent’s ability to move beyond its cognitive framework on its own.** One gap deserves particular attention. We explicitly tell an agent that a breakthrough is needed and give it ample time, tools and repeated opportunities to experiment. It still fails to discover a principle independently. As soon as someone teaches it the principle, it can apply it flexibly, identify where it holds and even correct its teacher. How wide is this gap? As opportunities to explore increase, does it narrow, disappear or persist?

**Build a benchmark for present and future frontier agents.** Teams can agree in advance on how to record exploration, test consequences and challenge explanations while leaving open the next cognitive framework, the route to discovering it and the problems it might solve. The benchmark should be reproducible, extend to new environments and enable future researchers to revisit cases we cannot settle today using knowledge they acquire later.

**Find the minimal conditions that make measurement possible.** When evaluators cannot decide even in principle under given conditions, the aim is to establish rigorously where the difficulty arises and what additional information or power to intervene could make a judgment possible. There is also a more fundamental question. Does cognition develop in levels, or do different abilities change continuously along dimensions that admit no common scale?

## Criteria

### What evidence would support an independent breakthrough?

Was a prediction borne out? Did the agent change how it views the problem? Did it bring about that change independently? The same experimental record may provide quite different degrees of support for these three judgments.

| Candidate evidence | Testing sufficiency | Testing necessity |
|---|---|---|
| Forming a new concept or compressing knowledge | Could recoding the information in an existing representation produce an equally concise description? | Might an important new insight initially require a longer description? |
| Transferring to new tasks or solving more problems | Could more search or a familiar abstraction reproduce the gains? | If a breakthrough changes which questions are worth asking, would existing tests detect it? |
| Helping others make further discoveries | Could giving others a ready-made tool that saves just as much computation produce the same progress? | Could a framework that cannot yet be taught have already changed how its creator thinks? |

Establishing a counterexample requires grounds independent of the indicator being tested. Cases where other evidence suggests a change in framework but scores have yet to improve on any existing task are especially worth preserving.

### How can we assess upper limits?

Under the same conditions, one independently confirmed success can refute a claim of impossibility. What repeated failures mean depends on how much opportunity the agent had to explore and how reliably evaluators could recognize a success. If evaluators miss most breakthroughs, we will record few successes even if breakthroughs are common. Estimating an upper bound on the probability of independent breakthroughs requires assumptions about sampling, the independence of repeated trials and the rate of missed detections.

### How could we prove that a measurement is impossible?

One approach is to construct two learning histories and establish independently that in one the agent retrieved a principle it already possessed and in the other it developed the principle on its own. Then prove that however evaluators use past observations to choose their next permitted intervention, the complete observable records have the same probability distribution under both histories. Finding a permitted intervention that distinguishes the two would refute this construction.

In seeking minimal additional conditions, specify how to order the information or interventions available, prove that the added conditions suffice and show why weaker ones fail. There may be several minimal sets of conditions, none contained in another.

AI can design controls, construct counterexamples, run experiments and check proofs. Specialists should consult primary materials to assess historical originality, the equivalence of principles expressed in different forms and the inferences about cognitive mechanisms that behavioral evidence supports. Disagreements among experts also provide material for studying the limits of observers.

## Open problems

### What can evaluators verify if they never understand the framework?

Let agents pose their own questions and commit in advance to predictions about future events and criteria for judging them wrong. Have independent teams choose interventions and replicate experiments. Include a control group that selectively reports easy predictions. Gradually expand the evidence available to evaluators and observe when they can identify errors, judge where knowledge came from or recognize changes they missed earlier. For cases with no visible consequences yet, investigate what records future evaluators would need to revisit them.

### What explains the gap between learning a principle and discovering it?

First let agents explore freely. Seal the exploration records before selecting candidate principles from other independent explorers’ findings or from knowledge acquired later. In separate sessions of the same model, compare no cues, an explicit call for a breakthrough without suggesting a direction, retrieval cues alone, access to the components of a principle and direct instruction in it. Increase exploration budgets in stages. At each stage give a control group the same resources to search among existing methods. Test understanding through unfamiliar applications, counterexamples and deliberately flawed steps in the instruction.

Compare which interventions close the gap. Teaching might bring prior knowledge to mind, and combining familiar components might itself produce a new cognitive framework. Under what conditions can we measure mastery, retrieval, combination and independent creation separately?

### How can we identify tools that pretraining has already supplied?

In systems with controlled training materials, vary exposure to a principle, equivalent formulations, component ideas and examples separately. Match training resources and compare subsequent independent exploration. For frontier models with inaccessible training histories, design paired tasks that look different but share a structure, and others that look similar but invalidate the old principle. Use controlled systems to test which kinds of prior knowledge these methods can detect, then study whether the findings extend to frontier models. Look for conditions under which different training histories remain indistinguishable.

### What might an assessment mistake for a breakthrough, and what might it miss?

Equip a system with a method in advance and conceal its source from evaluators. Test whether they mistake its first use for its invention. Then choose historical discoveries documented in primary sources, withhold later terminology and applications, and mix in equally promising attempts that saw little adoption. When can evaluators recognize the pivotal change? Compare cases where evaluators know the answer in advance, understand it only in hindsight or never understand it. Determine how far findings from historical tests can generalize.

### Does a new framework change the next discovery?

Give every group direct access to the same tool. Randomly assign a full explanation of the principle, an explanation missing key steps or generic advice of matching length. Balance compute and practice opportunities, then independently test the groups’ subsequent methods in new environments. Trace which gains come from greater fluency with the tool and which come from posing questions that were previously inexpressible. Investigate how much these differences tell us about whether the original creator moved beyond its own framework.

### How can the benchmark keep pace with the agents it measures?

Start with a publicly reproducible experiment. Publish environment generators, fixed controls, a resource allocation plan, a record format and procedures for independent review. Leave room for agents to pose new questions. When models, environments or access conditions change, reassess false positives and misses for cases with independent reference judgments and report the unresolved proportion separately. Establish when results across eras remain comparable and when the entire assessment should be abandoned.

## Sources

- François Chollet (2019), [On the Measure of Intelligence](https://arxiv.org/abs/1911.01547).
- Kevin Ellis et al. (2020), [DreamCoder: Growing generalizable, interpretable knowledge with wake-sleep Bayesian program learning](https://arxiv.org/abs/2006.08381).
- Zhaofeng Wu et al. (2024), [Reasoning or Reciting? Exploring the Capabilities and Limitations of Language Models Through Counterfactual Tasks](https://aclanthology.org/2024.naacl-long.102/).

The literature descriptions draw on the public abstracts. The first two papers use the [arXiv non-exclusive distribution license](https://arxiv.org/licenses/nonexclusive-distrib/1.0/license.html). For the third, see [ACL's CC BY 4.0 licensing information](https://aclanthology.org/faq/copyright/).

## Requirements

1. Identify which explanations of independent breakthroughs the study can distinguish and what observations would change the judgment. Questioning whether cognitive levels exist, refuting an experimental approach or proposing a different line of inquiry can all advance the topic.
2. Record what each party knew at the start of exploration and who supplied prompts, principles, tools and external assistance at what point. Distinguish calibration on known targets from exploration with unknown targets.
3. Before an experiment, state how to judge the adequacy of exploration opportunities, when to stop and what differences would matter in practice. Report model versions, known and unknown training history, budgets and actual usage, independent repetitions, failures and unresolved cases. Preserve inputs and outputs for review.
4. Report direct observations, judgments about the sources of knowledge and inferences about capability limits separately. Specify which explanations remain viable and what changes the assessment might have missed.
