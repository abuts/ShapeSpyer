# 2. Use GitHub for Project Documentation

Date: 2026-Nov-06

## Status

Suggested

## Context

We need to store project documentation (Developer Guides, System Architecture, System Maintenance, Test Plans) somewhere that it is easy to read and update.

Documentation will directly reference Shapespyer project.

User documentation and Developer documentation are two two types of documentation present in the project, intended for two different audiences.


## Decision

We will store user documentation in the `Shapespyer/documentation/user_doc` folder. The user documentation will be written in `rst` file format. 
We link documentation compiled from from this folder to the pages [GitHub documentation](https://github.com/stfc.github.io//UShapeSpyer/vXXX) which is attached to the `stfs/Shapespyer` project on GitHub.

The documentation will be on request and deployed to the GitHub pages using github actions using normal developers workflow with the following differences:
Any changes to the documentation should be marked by "documentation" label. PR with this label will escape normal CI workflow, but will be run through documentation workflow which will build
html pages and push them into https://github.com/stfc.github.io//UShapeSpyer/unstable version. 

A release documentation will be compiled and pushed to https://github.com/stfc.github.io//UShapeSpyer/release version when release workflow is deployed.


We will store developers documentation in the `Shapespyer/documentation/dev_doc` folder. The changes to this documentation will be applied using normal development workflow.




## Consequences

- User documentation will be written in `rst`.
- Developer documentation will be written in markdown.
- Storing in the main source repository means changes can be tracked and reviewed through pull requests. 
- Documentation will be stored as part of the Shapespyer project [Horace/documentation](https://github.com/stfc/shapespyer.git).
