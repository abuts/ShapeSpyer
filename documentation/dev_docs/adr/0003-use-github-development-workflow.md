# 2. Use GitHub Development workflow.

Date: 2026-Nov-06

## Status

Suggested

## Context

To deliver and maintain reliable software we need to use best software development practices. The practice usually assumes work on a ticket in pairs, when one person does deals with issue and
 another review and approves the result.
The example of such practices may be found at https://google.github.io/eng-practices/review/developer/ and https://google.github.io/eng-practices/review/reviewer/ documents or in number of similar places. 

## Decision

- We will develop software basing on branches. Branch is created on the basis on ticket and should begin with ticket number followed by brief meaningful description i.e. Ticket #3 "Fix vector production in ..."
 should be named like `3_vector_prod`. A brunch should be created from the "develop" branch.
- Commits to a branch should be reasonably short and contain description of the work performed on a commit. Every description should start from clause "Re #TicketNumber Description",
 (e.g. Re #3 Unit test to validate vector production)" 
- Normal complete ticket should include set of unit tests which validate the code operations
- When work on ticket is complete, developer should create PR, which undergo CI validation. When CI succeeds, the issue is ready for review. If PR is not considered
- Other developer should review PR as soon as possible and accept its results if no substantial objections are risen. 
- The tickets should be as small as possible and if large issue has to be resolver, it should be separated into smaller sub-issues
- Big issues should be arranged in epics, which naturally subdivide itself into tickets. 
- Tickets created or resolved with the help of AI agents should generally follow the same guidelines.

## Consequences

- Following best software development practice would allow us to produce reliable and maintainable software.
