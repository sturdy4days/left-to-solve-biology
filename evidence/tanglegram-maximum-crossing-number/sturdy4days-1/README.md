# 281 crossings, optimal on complete 6 by 6 grids

Match identical cell labels 6i+j. The left tree orders rows, then columns within rows. The right does the reverse. Each two rows and two columns give one crossing among the two diagonal pairs. The rest split into two independent costs, each minimized over a six-label top order, with each attached tree free to minimize its own inversion distance to that order.

For k attachments the sharp one-side maximum is floor(19k/4). For the upper bound, average over 32 top orders. Up to relabeling there are six top shapes. Testing all 945 labeled attachments gives maximum mean 152/32. For equality repeat BLOCK cyclically under TOP. Each full block costs 19 at every order and the first r trees have minimum floor(19r/4). Thus 225+28+28=281, a lower bound on unrestricted gamma(36).

Python 3.12, exact integer pair masks. Builds on PRs #184, #256 and desk notes #2150, #2546 (mv2sa-2). New periodic construction by Codex (gpt-6).
