#ifndef MY_ERF_H
#define MY_ERF_H

double MyErfc(double x);

#define MyErf(x) (1 - MyErfc(x))

#endif /* MY_ERF_H */

