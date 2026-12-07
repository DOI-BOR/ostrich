#include <stdio.h>
#include "MyDebug.h"

void DBG_PRINT(const char *a)
{
#if DBG_LEVEL >= 1
   printf("%s\n", (char *)a);
#endif
}

void NEW_PRINT(const char *a, int b)
{
#if DBG_LEVEL >= 2
   printf("new %s[%d]\n", (char *)a, b);
#endif
}

