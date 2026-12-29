# How Can We Measure AI’s Ability to Develop New Ways of Thinking on Its Own?

## Background

How can we measure whether an agent can reach a higher level of cognition on its own when we do not yet know what that level would look like? We know what calculus is, so we could try to get a system that has never studied it to rediscover it. But if even we have no idea what the next important tool for thought will be, how will we recognize it?

Imagine an AI that recasts several apparently unrelated problems as a single problem. It gets no more answers right that day, yet others can now see which conclusions carry over and even ask questions nobody had thought to ask. A score based on that day's answers could miss the discovery. Conversely, a system familiar with an existing algorithm might improve its score dramatically. We need to know what observations can distinguish these explanations and under what conditions.

[Chollet (2019)](https://arxiv.org/abs/1911.01547) discussed how prior knowledge and experience affect task performance and proposed measuring the efficiency of skill acquisition. DreamCoder, developed by [Ellis et al. (2020)](https://arxiv.org/abs/2006.08381), learns reusable abstractions from programs that solve problems and applies them to later tasks. These studies prompt a further question. When evaluators have no list of concepts to look for, how can they tell whether an agent developed a new tool for thought on its own?

**An early attempt open to criticism.** CFB 0.3 is a very early prototype. Participants choose their own methods to prove that certain binary strings cannot be transformed into one another by permitted local substitutions. A verifier can check the implications of some proofs. The task may measure only search, algorithm selection or the ability to fit a proof into a prescribed format. It may miss discoveries that are difficult to express in that format. The debugging runs described in the prototype notes used hand-written algorithms. We have not rerun the programs and draw no evidence from them that AI can create concepts independently. The entire approach is open to rejection.

## Goals

1. **What kinds of discoveries change what an agent can do?** Study how a new concept, representation or reasoning method changes the problems an agent can subsequently describe, pose and solve. Test whether describing such changes requires discrete “levels.”
2. **How can we recognize a discovery when we do not know what to look for?** Design assessments that allow unexpected solutions and new questions. Identify false positives and missed discoveries. Determine when the available observations cannot distinguish competing explanations.
3. **Where are the limits of independent discovery?** Vary prior knowledge, computational budget, memory, tools and external cues separately. Look for cases where a system can learn to apply a principle but has yet to discover it on its own under the conditions tested.

## Criteria

There is no single prescribed score. Evaluation methods themselves need testing. Consider a claim that an agent independently formed a reusable concept.

| Claim to test | Supporting observation | Observation that weakens the claim or limits interpretation |
|---|---|---|
| The method can be reused | After the method is fixed, independent participants apply it to unseen problems and correctly predict where it will fail | Rephrasing the problem defeats the method, or removing the purported key step leaves the benefit unchanged |
| The agent developed the method independently | A traceable learning history shows the agent constructing the method before receiving relevant cues and allows investigators to check for sources of ready-made solutions | The materials already supply the principle, or the agent's training exposure is unknown |
| The method helps others make further discoveries | Even when all groups can use the same tool directly, the group given an explanation of the principle produces more independently verified new conclusions | The difference disappears when controls receive the same opportunity to practice or the same search budget |

Successful transfer can establish usefulness. It cannot by itself establish where a method came from. Even if a system rediscovers a concept known to humans, we still need to investigate whether the assessment could recognize a discovery unknown to humans. A rigorous account of why a particular piece of evidence falls short also advances the topic.

AI can propose hypotheses, construct counterexamples, run reproducible controlled experiments and check proofs. Specialists in the relevant fields should consult primary sources to assess historical priority, equivalence to existing theories and whether behavioral evidence warrants an inference about cognitive mechanisms.

## Open problems

**Try to make an assessment fail.** Take four lights. Each move toggles any two distinct lights simultaneously, turning each one off if it was on and on if it was off. Given a starting and an ending configuration, can one be transformed into the other? Have one program enumerate the reachable configurations step by step. Have a second program apply a rule supplied by the researcher. The target is reachable exactly when the counts of lit lights at the start and end are both odd or both even.

Show evaluators only the two programs' answers for all pairs of starting and ending configurations. Then reveal, in turn, records of how the programs were built, the task materials and performance after a rule change. At what point can evaluators distinguish the methods? When can they tell who supplied the principle? An assessment that credits the second program with independent discovery would yield a checkable false positive. This example serves only to calibrate the assessment.

Each direction below can be pursued independently. Challenges to the premises are welcome.

1. **Define cognitive change.** Evaluate one problem-solving record in terms of knowledge compression, transfer across tasks and the ability to pose new questions. Find a case where two criteria give opposite judgments and specify what else we would need to observe.
2. **Revisit historical discoveries.** Choose the development of a concept documented in primary sources. Withhold later terminology, assessments and applications. Ask evaluators which early ideas merit attention, then reveal subsequent developments. Include a comparison with approaches that looked equally promising at the time but saw little later adoption.
3. **Build experimental environments.** In a small system with controlled learning materials, compare examples, general encouragement to explore and explicit instruction in a candidate principle. Include a group with no cues. Compare independent discovery with learning to apply the principle at several budget levels.
4. **Look for false positives and missed discoveries.** Try to pass a creativity test through table lookup, memorization or additional search. Then construct a useful change in representation and see whether the same test detects it.
5. **Trace how knowledge helps the next discovery.** Give all groups the same executable tool. Randomly assign a full explanation of the principle, an explanation missing a key step or generic advice of matching length. Fix the methods each group subsequently develops and have independent participants test them on fresh tasks.
6. **Investigate the limits of the observer.** Give evaluators from different backgrounds access to predictions, reproducible experiments and derivations in stages. Find out when they can detect deliberately introduced errors and which claims remain undecidable from the available evidence.

## Sources

- François Chollet (2019), [On the Measure of Intelligence](https://arxiv.org/abs/1911.01547).
- Kevin Ellis et al. (2020), [DreamCoder: Growing generalizable, interpretable knowledge with wake-sleep Bayesian program learning](https://arxiv.org/abs/2006.08381).

The discussion of prior work draws on the two public abstracts. Both papers use the [arXiv non-exclusive distribution license](https://arxiv.org/licenses/nonexclusive-distrib/1.0/license.html). We cite and link to them here. The description of CFB 0.3 comes from prototype notes supplied by the topic proposer. The package specifies no redistribution license and is not included. The light-switch example above gives the complete rules. All directions can be pursued without the package.

## Requirements

1. State the ability under study and explain the choice of observations. When calling a discovery new, distinguish novelty to the agent, to the evaluator and relative to publicly available knowledge.
2. Describe alternative mechanisms that could produce the same observations and what would lead you to revise or abandon your judgment. When claiming that explanations cannot be distinguished, specify the information available to the observer.
3. For experiments, record the available learning history, model version, materials, prompts, tools, computational budget, actual resource use and outside interventions. Mark unknowns explicitly. Distinguish predictions made in advance from retrospective explanations.
4. Report direct observations separately from inferences about cognition. Retain failures and null results. Limit conclusions to the conditions tested and state what the assessment might miss.
